import math
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication.modal_basis import ModalBasis

_COMPONENTS = ("DISPLACEMENT_X", "DISPLACEMENT_Y", "DISPLACEMENT_Z", "ROTATION_X", "ROTATION_Y", "ROTATION_Z")
_REACTIONS = {"DISPLACEMENT" : "REACTION", "ROTATION" : "REACTION_MOMENT"}


def _get(name):
    return KM.KratosGlobals.GetVariable(name)


def _symmetrise(matrix):
    return 0.5 * (matrix + matrix.T)


def CalculateModes(model_part, number_of_modes, eigensolver_settings=None):
    """Solves the eigenvalue problem of the model part with its present supports, and returns its ModalBasis

    Small problems are solved with dense matrices. In the others the number of eigenvalues is checked, because the iterative solver can miss one of two equal ones, and it is repeated with more if any is missing.
    """
    utility = SMA.ModalBasisUtility(model_part)
    stiffness = utility.Condense(utility.AssembleMatrix(model_part, "stiffness"))
    if number_of_modes > stiffness.Size1(): raise Exception("{} modes of {} have been requested, which has {} free degrees of freedom.".format(number_of_modes, model_part.FullName(), stiffness.Size1()))
    if stiffness.Size1() <= 500:
        mass = utility.Condense(utility.AssembleMatrix(model_part, "mass"))
        eigenvalues, vectors = _solve_eigenvalues(_to_dense(stiffness), _to_dense(mass), number_of_modes)
        basis = ModalBasis.__new__(ModalBasis)
        basis._Initialize(utility, eigenvalues, np.array([np.array(utility.ExpandVector(KM.Vector(vector))) for vector in vectors.T]), (0.0, 0.0, 0.0))
        basis.model_part = model_part
        return basis

    from KratosMultiphysics import eigen_solver_factory
    settings = KM.Parameters("""{"solver_type" : "spectra_sym_g_eigs_shift", "max_iteration" : 1000, "echo_level" : 0}""") if eigensolver_settings is None else eigensolver_settings.Clone()
    requested = number_of_modes
    for _ in range(4):
        if settings.Has("number_of_eigenvalues"): settings.RemoveValue("number_of_eigenvalues")
        settings.AddInt("number_of_eigenvalues", min(requested, stiffness.Size1() // 2))
        builder = KM.ResidualBasedBlockBuilderAndSolver(eigen_solver_factory.ConstructSolver(settings.Clone()))
        SMA.EigensolverStrategy(model_part, SMA.EigensolverDynamicScheme(), builder, 0.0, 1.0, False, False).Solve()
        basis = ModalBasis(model_part)
        last = basis.eigenvalues[number_of_modes - 1]
        found = int((basis.eigenvalues < last * (1.0 + 1.0e-6)).sum())
        if utility.CountEigenvaluesBelow(last * (1.0 + 1.0e-6)) <= found:
            basis._Initialize(basis.utility, basis.eigenvalues[:number_of_modes], basis.modes[:number_of_modes], basis.center)
            return basis
        requested *= 2
    raise Exception("The eigenvalue solver misses some modes of {}.".format(model_part.FullName()))


def _to_dense(matrix):
    size, product = matrix.Size1(), KM.Vector(matrix.Size1())
    result, unit = np.zeros((size, size)), KM.Vector(size, 0.0)
    for i in range(size):
        unit[i] = 1.0
        KM.UblasSparseSpace().Mult(matrix, unit, product)
        result[:, i] = np.array(product)
        unit[i] = 0.0
    return result


def CreateRotation(axis, angle):
    """Rotation matrix. The angle is in radians"""
    x, y, z = np.asarray(axis, dtype=float) / np.linalg.norm(axis)
    skew = np.array([[0.0, -z, y], [z, 0.0, -x], [-y, x, 0.0]])
    return np.eye(3) + math.sin(angle) * skew + (1.0 - math.cos(angle)) * skew @ skew


class ReducedPart:
    """Matrices of a part of a structure with the displacements of its interface nodes and some generalised coordinates as unknowns

    "components" has for each row of the matrices 6 i + c, where i is the position of the node in "node_ids" and "coordinates", and c is 0 to 2 for DISPLACEMENT and 3 to 5 for ROTATION. The last "number_of_modes" rows are the generalised
    coordinates q. "basis" has in each row the displacements of the part for a unit value of each unknown, with the degrees of freedom of "dof_node_ids" and "dof_names".
    """

    def __init__(self, **data):
        for name in ("stiffness", "mass", "damping", "components", "coordinates", "node_ids", "basis", "dof_node_ids", "dof_names", "frequencies"): setattr(self, name, np.asarray(data[name]))
        self.number_of_modes = len(self.stiffness) - len(self.components)
        self._properties = {}

    @property
    def size(self):
        return len(self.stiffness)

    def Save(self, file_name):
        with open(file_name, "wb") as file:
            np.savez_compressed(file, **{name : getattr(self, name) for name in ("stiffness", "mass", "damping", "components", "coordinates", "node_ids", "basis", "dof_node_ids", "dof_names", "frequencies")})

    @classmethod
    def Load(cls, file_name):
        with np.load(file_name, allow_pickle=False) as data: return cls(**data)

    def ReduceLoad(self, force):
        """Generalised forces of a vector with the degrees of freedom of the part"""
        return self.basis @ np.asarray(force)

    def Expand(self, unknowns):
        """Displacements of all the part"""
        return np.asarray(unknowns) @ self.basis

    def CalculateFrequencies(self, fixed=()):
        """Frequencies of the part, with some rows fixed"""
        keep = [i for i in range(self.size) if i not in set(fixed)]
        return _solve_eigenvalues(self.stiffness[np.ix_(keep, keep)], self.mass[np.ix_(keep, keep)])[0]**0.5 / (2.0 * math.pi)

    def AddToModelPart(self, model_part, rotation=None, translation=(0.0, 0.0, 0.0), tolerance=1.0e-6, create_nodes=False, node_ids=None):
        """Adds the part, rotated around the origin and then translated, and returns its Superelement

        The interface nodes are found in the model part by their coordinates. "tolerance" is relative to the size of the interface. With "node_ids" they are given, in the order of "coordinates". The degrees of freedom are added if they do not exist, so it can be before or after the ones of the solver.
        """
        rotation = np.eye(3) if rotation is None else np.asarray(rotation, dtype=float)
        if not np.allclose(rotation @ rotation.T, np.eye(3), atol=1.0e-10) or np.linalg.det(rotation) < 0.0: raise Exception("The rotation of the superelement is not a rotation matrix.")
        root = model_part.GetRootModelPart()
        positions = self.coordinates @ rotation.T + np.asarray(translation, dtype=float)
        size = np.ptp(positions, axis=0).max(initial=0.0)
        nodes, next_id = list(root.Nodes), root.GetCommunicator().GetDataCommunicator().MaxAll(max((node.Id for node in root.Nodes), default=0)) + 1
        existing = np.array([(node.X0, node.Y0, node.Z0) for node in nodes]).reshape(-1, 3)
        interface = []
        for position in positions if node_ids is None else []:
            distances = np.linalg.norm(existing - position, axis=1)
            index = int(distances.argmin()) if len(distances) > 0 else -1
            if index >= 0 and distances[index] <= tolerance * (size if size > 0.0 else 1.0):
                interface.append(nodes[index].Id)
            elif create_nodes:
                model_part.CreateNewNode(next_id, *map(float, position))
                interface.append(next_id)
                next_id += 1
            else:
                raise Exception("There is no node of {} in the position ({:.6g}, {:.6g}, {:.6g}) of the interface of the superelement.".format(root.FullName(), *position))
        if node_ids is not None: interface = [int(node_id) for node_id in node_ids]
        if len(interface) != len(positions): raise Exception("The superelement needs {} interface nodes.".format(len(positions)))
        if len(set(interface)) < len(interface): raise Exception("Two nodes of the interface of the superelement are the same node of {}.".format(root.FullName()))

        center, modal = positions.mean(axis=0), []
        for _ in range((self.number_of_modes + 2) // 3):
            model_part.CreateNewNode(next_id, *map(float, center))
            modal.append(next_id)
            next_id += 1
        # The same degrees of freedom as in the other nodes, if the solver has already added them
        kinds = [name for name in ("DISPLACEMENT", "VELOCITY", "ACCELERATION", "ROTATION", "ANGULAR_VELOCITY", "ANGULAR_ACCELERATION") if len(nodes) > 0 and nodes[0].SolutionStepsDataHas(_get(name)) and nodes[0].HasDofFor(_get(name + "_X"))]
        for position, node_id in enumerate(interface + modal):
            node = root.GetNode(node_id)
            for kind in kinds:
                for axis in "XYZ": self._AddDof(node, kind, axis)
            if position >= len(interface):
                # The components that are not used
                for axis in range(3):
                    index = 3 * (position - len(interface)) + axis
                    if index >= self.number_of_modes: self._Fix(node, "DISPLACEMENT", "XYZ"[axis])
                    if node.SolutionStepsDataHas(KM.ROTATION): self._Fix(node, "ROTATION", "XYZ"[axis])
        for value in self.components: self._AddDof(root.GetNode(interface[value // 6]), *_COMPONENTS[value % 6].split("_"))
        for i in range(self.number_of_modes): self._AddDof(root.GetNode(modal[i // 3]), "DISPLACEMENT", "XYZ"[i % 3])

        if root.FullName() not in self._properties:
            properties = root.CreateNewProperties(max((item.Id for item in root.Properties), default=0) + 1)
            dofs = [float(value) for value in self.components] + [6.0 * (len(interface) + i // 3) + i % 3 for i in range(self.number_of_modes)]
            properties.SetValue(SMA.SUPERELEMENT_DOFS, KM.Vector(dofs))
            properties.SetValue(SMA.SUPERELEMENT_NUMBER_OF_MODES, int(self.number_of_modes))
            for variable, matrix in ((SMA.DISCRETE_STIFFNESS_MATRIX, self.stiffness), (SMA.DISCRETE_MASS_MATRIX, self.mass), (SMA.DISCRETE_DAMPING_MATRIX, self.damping)):
                if np.any(matrix): properties.SetValue(variable, KM.Matrix(matrix))
            self._properties[root.FullName()] = properties
        element_id = max((element.Id for element in root.Elements), default=0) + 1
        element = model_part.CreateNewElement("Superelement", element_id, interface + modal, self._properties[root.FullName()])
        if not np.allclose(rotation, np.eye(3), atol=1.0e-14):
            element.SetValue(KM.LOCAL_AXIS_1, KM.Array3(rotation[:, 0]))
            element.SetValue(KM.LOCAL_AXIS_2, KM.Array3(rotation[:, 1]))
        return Superelement(self, element, model_part, rotation, interface, modal)

    @staticmethod
    def _AddDof(node, kind, axis):
        variable = _get(kind + "_" + axis)
        if node.HasDofFor(variable): return
        reaction = _get(_REACTIONS[kind] + "_" + axis) if kind in _REACTIONS else None
        if reaction is not None and node.SolutionStepsDataHas(reaction): node.AddDof(variable, reaction)
        else: node.AddDof(variable)

    @classmethod
    def _Fix(cls, node, kind, axis):
        cls._AddDof(node, kind, axis)
        node.Fix(_get(kind + "_" + axis))


class Superelement:
    """A ReducedPart in a model part"""

    def __init__(self, part, element, model_part, rotation, interface_node_ids, modal_node_ids):
        self.part, self.element, self.model_part, self.rotation, self.interface_node_ids, self.modal_node_ids = part, element, model_part, rotation, interface_node_ids, modal_node_ids

    def SetLoad(self, load):
        """Generalised forces, such as the ones of ReducedPart.ReduceLoad, in the axes of the part"""
        self.element.SetValue(SMA.SUPERELEMENT_LOAD, KM.Vector(np.asarray(load, dtype=float)))

    def GetUnknowns(self):
        """Displacements of the interface in the axes of the part, and generalised coordinates"""
        return np.array(self.element.Calculate(SMA.SUPERELEMENT_COORDINATES, self.model_part.ProcessInfo))

    def GetDisplacements(self):
        """Displacements of all the part, in its axes. With SubstructureReduction.SetSolution they go to the original mesh, where the stresses can be calculated"""
        return self.part.Expand(self.GetUnknowns())


class SubstructureReduction:
    """Method of Craig and Bampton for a part of a structure

    The displacements are u = Psi u_b + Phi q, where u_b are the ones of the interface, Psi the static solutions for unit displacements of the interface, and Phi the first modes of the part with its interface fixed. Without modes it is the static
    condensation, which is exact in statics, also with loads on the interface.

    The model part has all the mesh of the part with its materials, its degrees of freedom and its own supports, if it has any, which are kept fixed. It must be linear. The fixed interface is only for the calculations, and it is released at the end.

    R.R. Craig, M.C.C. Bampton, Coupling of substructures for dynamic analyses, AIAA Journal 6, 1968.
    """

    def __init__(self, model_part, interface_node_ids, number_of_modes, eigensolver_settings=None):
        self.model_part = model_part
        self.interface_node_ids = [int(node_id) for node_id in interface_node_ids]
        nodes = [model_part.GetNode(node_id) for node_id in self.interface_node_ids]
        components, fixed = [], []
        for i, node in enumerate(nodes):
            for c, name in enumerate(_COMPONENTS):
                variable = _get(name)
                if node.SolutionStepsDataHas(variable) and node.HasDofFor(variable) and not node.IsFixed(variable):
                    components.append(6 * i + c)
                    fixed.append((node, variable))
        try:
            for node, variable in fixed: node.Fix(variable)
            if number_of_modes > 0:
                basis = CalculateModes(model_part, number_of_modes, eigensolver_settings)
                self.utility, modes, frequencies = basis.utility, basis.modes / np.sqrt(basis.generalised_masses)[:, None], basis.frequencies
            else:
                self.utility, frequencies = SMA.ModalBasisUtility(model_part), np.zeros(0)
                modes = np.zeros((0, self.utility.GetNumberOfDofs()))
            ids, names = list(self.utility.GetDofNodeIds()), list(self.utility.GetDofVariableNames())
            position = {key : i for i, key in enumerate(zip(ids, names))}
            # The elements can have degrees of freedom that are not in the matrices, as the displacement Z of the plane ones
            components = [value for value in components if (self.interface_node_ids[value // 6], _COMPONENTS[value % 6]) in position]
            static = np.zeros((len(components), len(ids)))
            for row, value in enumerate(components):
                motion = KM.Vector(len(ids), 0.0)
                motion[position[(self.interface_node_ids[value // 6], _COMPONENTS[value % 6])]] = 1.0
                static[row] = self.utility.SolveSupportMotion(motion)
            transformation = np.vstack((static, modes))
            stiffness = np.array([self.utility.MultiplyStiffness(KM.Vector(row)) for row in transformation]) @ transformation.T
            mass = np.array([self.utility.MultiplyMass(KM.Vector(row)) for row in transformation]) @ transformation.T
            # The modes and the static solutions are orthogonal with respect to K
            stiffness[:len(static), len(static):] = 0.0
            stiffness[len(static):, :len(static)] = 0.0
            damping_matrix, product = self.utility.AssembleMatrix(model_part, "damping"), KM.Vector(len(ids))
            damping = np.zeros_like(mass)
            for i, row in enumerate(transformation):
                KM.UblasSparseSpace().Mult(damping_matrix, KM.Vector(row), product)
                damping[i] = transformation @ np.array(product)
        finally:
            for node, variable in fixed: node.Free(variable)
        self.position = position
        self.part = ReducedPart(stiffness=_symmetrise(stiffness), mass=_symmetrise(mass), damping=_symmetrise(damping), components=np.array(components, dtype=int), coordinates=np.array([(node.X0, node.Y0, node.Z0) for node in nodes]),
            node_ids=np.array(self.interface_node_ids), basis=transformation, dof_node_ids=np.array(ids), dof_names=np.array(names), frequencies=frequencies)

    def CalculateLoad(self):
        """Generalised forces of the loads of the conditions and of the elements of the part, such as the weight, with their present values"""
        return CalculateLoad(self.part, self.model_part)

    def SetSolution(self, displacements):
        """Writes the displacements in the nodes of the part, to calculate its stresses"""
        self.utility.SetSolution(KM.Vector(np.asarray(displacements, dtype=float)))


def CalculateLoad(part, model_part):
    """Generalised forces of a part with the loads of its original mesh. The displacements of its nodes must be zero"""
    builder = KM.ResidualBasedBlockBuilderAndSolver(KM.SkylineLUFactorizationSolver())
    builder.SetEchoLevel(0)
    scheme = KM.ResidualBasedIncrementalUpdateStaticScheme()
    builder.SetUpDofSet(scheme, model_part)
    builder.SetUpSystem(model_part)
    force = KM.Vector(builder.GetEquationSystemSize(), 0.0)
    builder.BuildRHS(scheme, model_part, force)
    values = np.array([force[model_part.GetNode(int(node_id)).GetDof(_get(str(name))).EquationId] for node_id, name in zip(part.dof_node_ids, part.dof_names)])
    return part.ReduceLoad(values)


def _solve_eigenvalues(stiffness, mass, number_of_modes=None):
    """Dense problem, symmetric or Hermitian. The unknowns without mass are condensed. The modes are the columns"""
    scale = np.abs(np.diag(mass)).max()
    values, vectors = np.linalg.eigh(mass)
    with_mass = values > 1.0e-12 * scale
    if not with_mass.all():
        null, rest = vectors[:, ~with_mass], vectors[:, with_mass]
        condensed = rest - null @ np.linalg.solve(null.conj().T @ stiffness @ null, null.conj().T @ stiffness @ rest)
    else:
        condensed = vectors
    factor = np.linalg.cholesky(condensed.conj().T @ mass @ condensed)
    inverse = np.linalg.inv(factor)
    reduced = inverse @ (condensed.conj().T @ stiffness @ condensed) @ inverse.conj().T
    eigenvalues, modes = np.linalg.eigh(0.5 * (reduced + reduced.conj().T))
    modes = condensed @ inverse.conj().T @ modes
    return np.maximum(eigenvalues[:number_of_modes], 0.0), modes[:, :number_of_modes]


class CyclicSymmetry:
    """Modes of a structure made of equal sectors, from the ReducedPart of one sector

    The displacements of the sector k are exp(2 pi i n k / N) R^k u, where n is the harmonic, from 0 to N / 2, and R is the rotation between two sectors. So the nodes of the right side follow the ones of the left side, and there is a small
    Hermitian problem for each harmonic. The frequencies of 0 < n < N / 2 are double in the complete structure.

    The interface of the part must have the nodes of both sides. Each node of the right side is the rotated position of one of the left side, and the nodes in the axis are in both of them.
    """

    def __init__(self, part, number_of_sectors, axis=(0.0, 0.0, 1.0), point=(0.0, 0.0, 0.0), tolerance=1.0e-6):
        self.part, self.number_of_sectors = part, int(number_of_sectors)
        self.rotation = CreateRotation(axis, 2.0 * math.pi / self.number_of_sectors)
        point, coordinates = np.asarray(point, dtype=float), part.coordinates
        rotated = (coordinates - point) @ self.rotation.T + point
        size = np.ptp(coordinates, axis=0).max()
        self.pairs = [] # Left and right
        for i, position in enumerate(rotated):
            distances = np.linalg.norm(coordinates - position, axis=1)
            if distances.min() <= tolerance * size: self.pairs.append((i, int(distances.argmin())))
        if not self.pairs: raise Exception("The interface of the sector does not have nodes that are in the same position after a rotation of 1 / {} of a turn.".format(self.number_of_sectors))
        self._rows = {int(value) : row for row, value in enumerate(part.components)}

    @property
    def harmonics(self):
        return range(self.number_of_sectors // 2 + 1)

    def _GetTransformation(self, harmonic):
        """Basis of the motions that fulfil the condition of both sides"""
        phase = np.exp(2.0j * math.pi * harmonic / self.number_of_sectors)
        size, conditions = self.part.size, []
        for left, right in self.pairs:
            for triad in (0, 3):
                for c in range(3):
                    condition = np.zeros(size, dtype=complex)
                    row = self._rows.get(6 * right + triad + c)
                    if row is not None: condition[row] += 1.0
                    for d in range(3):
                        column = self._rows.get(6 * left + triad + d)
                        if column is not None: condition[column] -= phase * self.rotation[c, d]
                        elif row is not None and abs(self.rotation[c, d]) > 1.0e-12 and self._rows.get(6 * right + triad + d) is not None: raise Exception("The two sides of the sector do not have the same degrees of freedom.")
                    if np.abs(condition).max() > 1.0e-12: conditions.append(condition)
        slaves = [self._rows[6 * right + c] for left, right in self.pairs if left != right for c in range(6) if 6 * right + c in self._rows]
        conditions = np.array(conditions)
        if len(slaves) == len(conditions):
            masters = [i for i in range(size) if i not in set(slaves)]
            transformation = np.zeros((size, len(masters)), dtype=complex)
            transformation[masters, range(len(masters))] = 1.0
            transformation[slaves] = -np.linalg.solve(conditions[:, slaves], conditions[:, masters])
            return transformation
        # With nodes in the axis
        _, values, vectors = np.linalg.svd(conditions)
        rank = int((values > 1.0e-10 * values[0]).sum())
        return vectors[rank:].conj().T

    def Solve(self, harmonic, number_of_modes):
        """Frequencies, and the complex unknowns of the part in the columns"""
        transformation = self._GetTransformation(harmonic)
        stiffness, mass = (transformation.conj().T @ matrix @ transformation for matrix in (self.part.stiffness, self.part.mass))
        eigenvalues, modes = _solve_eigenvalues(stiffness, mass, number_of_modes)
        return np.sqrt(eigenvalues) / (2.0 * math.pi), transformation @ modes

    def GetAllFrequencies(self, number_of_modes):
        """Frequencies of the complete structure, sorted, with their harmonics. The double ones appear twice"""
        rows = []
        for harmonic in self.harmonics:
            multiplicity = 1 if harmonic == 0 or 2 * harmonic == self.number_of_sectors else 2
            rows += [(frequency, harmonic) for frequency in self.Solve(harmonic, number_of_modes)[0] for _ in range(multiplicity)]
        return sorted(rows)[:number_of_modes]

    def GetSectorMotion(self, mode, harmonic, sector, angle=0.0):
        """Real displacements of the sector, in the axes of the first one rotated with it, for the vector of Solve"""
        phase = np.exp(1.0j * (2.0 * math.pi * harmonic * sector / self.number_of_sectors + angle))
        return self.part.Expand(np.real(phase * np.asarray(mode)))


def ReduceInterface(model_part, node_ids, number_of_modes, eigensolver_settings=None):
    """Describes the displacements of some interface nodes with the first modes of the superelements that have their generalised coordinates fixed

    All the nodes follow some auxiliary nodes, whose DISPLACEMENT are the coordinates of these modes. The mass and the stiffness of the other elements of the model part are also used. Returns the ids of the auxiliary nodes.

    M.P. Castanier, Y.C. Tan, C. Pierre, Characteristic constraint modes for component mode synthesis, AIAA Journal 39, 2001.
    """
    root, node_ids = model_part.GetRootModelPart(), [int(node_id) for node_id in node_ids]
    interface, fixed = set(node_ids), []
    for node in root.Nodes:
        if node.Id in interface: continue
        for name in _COMPONENTS:
            variable = _get(name)
            if node.SolutionStepsDataHas(variable) and node.HasDofFor(variable) and not node.IsFixed(variable): fixed.append((node, variable))
    try:
        for node, variable in fixed: node.Fix(variable)
        basis = CalculateModes(root, number_of_modes, eigensolver_settings)
    finally:
        for node, variable in fixed: node.Free(variable)
    rows = [(root.GetNode(node_id), _get(name), column) for column, (node_id, name) in enumerate(zip(basis.utility.GetDofNodeIds(), basis.utility.GetDofVariableNames())) if node_id in interface and not root.GetNode(node_id).IsFixed(_get(name))]
    modes = basis.modes / np.sqrt(basis.generalised_masses)[:, None]
    center = np.mean([(root.GetNode(node_id).X0, root.GetNode(node_id).Y0, root.GetNode(node_id).Z0) for node_id in node_ids], axis=0)
    next_id, auxiliary, masters = max(node.Id for node in root.Nodes) + 1, [], []
    for i in range((number_of_modes + 2) // 3):
        node = model_part.CreateNewNode(next_id + i, *map(float, center))
        auxiliary.append(next_id + i)
        for axis in range(3):
            ReducedPart._AddDof(node, "DISPLACEMENT", "XYZ"[axis])
            if 3 * i + axis < number_of_modes: masters.append(node.GetDof(_get("DISPLACEMENT_" + "XYZ"[axis])))
            else: ReducedPart._Fix(node, "DISPLACEMENT", "XYZ"[axis])
            if node.SolutionStepsDataHas(KM.ROTATION): ReducedPart._Fix(node, "ROTATION", "XYZ"[axis])
    constraint_id = max((constraint.Id for constraint in root.MasterSlaveConstraints), default=0) + 1
    for i, (node, variable, column) in enumerate(rows):
        relation = KM.Matrix(1, number_of_modes)
        for j in range(number_of_modes): relation[0, j] = modes[j, column]
        model_part.CreateNewMasterSlaveConstraint("LinearMasterSlaveConstraint", constraint_id + i, masters, [node.GetDof(variable)], relation, KM.Vector(1, 0.0))
    return auxiliary


def TieInterfaces(slave_model_part, master_model_part, components=("DISPLACEMENT_X", "DISPLACEMENT_Y", "DISPLACEMENT_Z"), tolerance=1.0e-10):
    """Joins two interfaces with different meshes, with constraints: the displacement jump is zero in the mean with the shape functions of the slave side (mortar method)

    Both model parts must have the conditions of their side (lines of 2 nodes, or faces of 3 and 4 nodes), with the normals of both sides in opposite directions. The slave nodes cannot be fixed. The constraints are added to the slave model part.
    A linear field of displacements goes through the interface without error.
    """
    model = KM.Model()
    sides = []
    for name, model_part in (("slave", slave_model_part), ("master", master_model_part)):
        side = model.CreateModelPart(name)
        side.ProcessInfo[KM.DOMAIN_SIZE] = slave_model_part.ProcessInfo[KM.DOMAIN_SIZE]
        for variable in (KM.NORMAL, KM.DISPLACEMENT): side.AddNodalSolutionStepVariable(variable)
        properties = side.CreateNewProperties(0)
        conditions = list(model_part.Conditions)
        if not conditions: raise Exception("{} does not have conditions, and they are the mesh of the interface.".format(model_part.FullName()))
        for node_id in sorted({node.Id for condition in conditions for node in condition.GetNodes()}):
            node = model_part.GetNode(node_id)
            side.CreateNewNode(node_id, node.X0, node.Y0, node.Z0)
        for i, condition in enumerate(conditions):
            ids = [node.Id for node in condition.GetNodes()]
            names = {2 : "LineCondition2D2N", 3 : "SurfaceCondition3D3N", 4 : "SurfaceCondition3D4N"}
            if len(ids) not in names: raise Exception("The interfaces must have linear conditions.")
            side.CreateNewCondition(names[len(ids)], i + 1, ids, properties)
        sides.append(side)
    slave, master = sides
    masters = list(master.Nodes)
    operator = np.zeros((slave.NumberOfNodes(), len(masters)))
    dimension = slave_model_part.ProcessInfo[KM.DOMAIN_SIZE]
    for first in range(0, len(masters), dimension): # Each component of the mapping is the one of a different node
        KM.VariableUtils().SetHistoricalVariableToZero(KM.DISPLACEMENT, master.Nodes)
        KM.VariableUtils().SetHistoricalVariableToZero(KM.DISPLACEMENT, slave.Nodes)
        group = masters[first:first + dimension]
        for axis, node in enumerate(group): node.SetSolutionStepValue(_get("DISPLACEMENT_" + "XYZ"[axis]), 1.0)
        settings = KM.Parameters("""{"origin_variable" : "DISPLACEMENT", "absolute_convergence_tolerance" : 1.0e-14, "relative_convergence_tolerance" : 1.0e-12, "max_number_iterations" : 50}""")
        KM.SimpleMortarMapperProcess(master, slave, settings).Execute()
        for row, node in enumerate(slave.Nodes):
            values = node.GetSolutionStepValue(KM.DISPLACEMENT)
            for axis in range(len(group)): operator[row, first + axis] = values[axis]
    operator[np.abs(operator) < tolerance] = 0.0
    if np.abs(operator.sum(axis=1) - 1.0).max() > 1.0e-6: raise Exception("The interfaces {} and {} do not cover the same surface, or their normals have the same direction.".format(slave_model_part.FullName(), master_model_part.FullName()))

    root = slave_model_part.GetRootModelPart()
    constraint_id = max((constraint.Id for constraint in root.MasterSlaveConstraints), default=0) + 1
    for node, weights in zip(slave.Nodes, operator):
        used = np.flatnonzero(weights)
        for name in components:
            variable = _get(name)
            dof_node = slave_model_part.GetNode(node.Id)
            if not dof_node.HasDofFor(variable): continue
            relation = KM.Matrix(1, len(used))
            for j, index in enumerate(used): relation[0, j] = weights[index]
            slave_model_part.CreateNewMasterSlaveConstraint("LinearMasterSlaveConstraint", constraint_id, [master_model_part.GetNode(masters[index].Id).GetDof(variable) for index in used], [dof_node.GetDof(variable)], relation, KM.Vector(1, 0.0))
            constraint_id += 1
    return operator
