import math
import os

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication.seismic.liquid_tank import LiquidTank
from KratosMultiphysics.StructuralMechanicsApplication.tank_seismic_pressure_process import TankSeismicPressureProcess

R, H, DENSITY = 5.0, 5.0, 1000.0


def _create_tank(reverse=False, divisions=(48, 20), tilt=None, wall_height=H):
    """Faces of the wall and of the bottom, with the normal to the liquid"""
    model = KM.Model()
    model_part = model.CreateModelPart("tank")
    for variable in (KM.DISPLACEMENT, KM.REACTION, KM.POSITIVE_FACE_PRESSURE, KM.NEGATIVE_FACE_PRESSURE): model_part.AddNodalSolutionStepVariable(variable)
    model_part.ProcessInfo[KM.DOMAIN_SIZE] = 3
    properties = model_part.CreateNewProperties(1)
    rotation = np.eye(3) if tilt is None else tilt
    number, levels = divisions
    nodes = {}

    def get(kind, i, j):
        r, z = (R, wall_height * j / levels) if kind == "wall" else (R * j / levels, 0.0)
        if kind == "bottom" and j == levels: return get("wall", i, 0)
        key = (kind, i % number if (kind == "wall" or j > 0) else 0, j)
        if key not in nodes:
            angle = 2.0 * math.pi * i / number
            nodes[key] = model_part.CreateNewNode(len(nodes) + 1, *map(float, rotation @ [r * math.cos(angle), r * math.sin(angle), z])).Id
        return nodes[key]
    for kind in ("wall", "bottom"):
        for i in range(number):
            for j in range(levels):
                ids = [get(kind, i, j), get(kind, i, j + 1), get(kind, i + 1, j + 1), get(kind, i + 1, j)] if kind == "wall" else [get(kind, i, j), get(kind, i, j + 1), get(kind, i + 1, j + 1), get(kind, i + 1, j)]
                ids = list(dict.fromkeys(ids))
                if reverse: ids = ids[::-1]
                model_part.CreateNewCondition("SurfaceLoadCondition3D{}N".format(len(ids)), model_part.NumberOfConditions() + 1, ids, properties)
    for variable, reaction in ((KM.DISPLACEMENT_X, KM.REACTION_X), (KM.DISPLACEMENT_Y, KM.REACTION_Y), (KM.DISPLACEMENT_Z, KM.REACTION_Z)): KM.VariableUtils().AddDof(variable, reaction, model_part)
    return model, model_part


def _resultant(model_part):
    """Force and moment of the loads of the conditions, around the origin"""
    force, moment = np.zeros(3), np.zeros(3)
    for condition in model_part.Conditions:
        vector = KM.Vector()
        condition.Initialize(model_part.ProcessInfo)
        condition.CalculateRightHandSide(vector, model_part.ProcessInfo)
        for value, node in zip(np.array(vector).reshape(-1, 3), condition.GetNodes()):
            force += value
            moment += np.cross([node.X0, node.Y0, node.Z0], value)
    return force, moment


def _process(model, **settings):
    parameters = KM.Parameters("""{"model_part_name" : "tank", "tank" : {"radius" : %f, "liquid_height" : %f}, "accelerations" : {}}""" % (R, H))
    for name, value in settings.pop("accelerations", {}).items():
        if isinstance(value, list): parameters["accelerations"].AddValue(name, KM.Parameters('{"v" : %s}' % str(value))["v"])
        else: parameters["accelerations"].AddDouble(name, value)
    for name, value in settings.items():
        if isinstance(value, str): parameters.AddString(name, value)
        elif isinstance(value, int): parameters.AddInt(name, value)
        elif isinstance(value, list): parameters.AddValue(name, KM.Parameters('{"v" : %s}' % str(value))["v"])
        elif isinstance(value, dict): parameters["tank"].AddVector(*next(iter(value.items())))
        else: parameters.AddDouble(name, value)
    process = TankSeismicPressureProcess(model, parameters)
    process.ExecuteInitialize()
    process.ExecuteInitializeSolutionStep()
    return process


class TestTankPressure(KratosUnittest.TestCase):
    def test_masses(self):
        """Masses of Haroun and Housner, with the mass of the convective mode, and the balance of the forces"""
        for slenderness, impulsive, convective in ((0.5, 0.300, 0.660), (1.0, 0.548, 0.432), (2.0, 0.763, 0.227)):
            tank = LiquidTank(1.0, slenderness, 1.0, number_of_convective_modes=12)
            mass, height, total_height = tank.GetImpulsiveMass()
            self.assertAlmostEqual(mass / tank.mass, impulsive, 3)
            self.assertAlmostEqual(tank.GetConvectiveMass()[0] / tank.mass, convective, 3)
            # If all the modes move with the ground, the liquid is a rigid body: its pressure is linear in the direction of the motion
            modes = [(mass, height, total_height)] + [tank.GetConvectiveMass(i) for i in range(12)]
            self.assertAlmostEqual(sum(mode[0] for mode in modes) / tank.mass, 1.0, 3)
            self.assertAlmostEqual(sum(mode[0] * mode[1] for mode in modes) / (0.5 * tank.mass * slenderness), 1.0, 2)
            self.assertAlmostEqual(sum(mode[0] * mode[2] for mode in modes) / (tank.mass * (0.5 * slenderness + 0.25 / slenderness)), 1.0, 2)

    def test_pressures(self):
        # In a slender tank all the mass moves with the wall
        self.assertAlmostEqual(LiquidTank(0.05, 1.0, 1.0).CalculateImpulsivePressure(0.05, 0.0).item(), 0.0500, 4)
        # In a wide one it is a plane wall
        self.assertAlmostEqual(LiquidTank(200.0, 1.0, 1.0).CalculateImpulsivePressure(200.0, 0.0).item(), 8.0 / math.pi**2 * 0.9159656, 2)
        tank = LiquidTank(R, H, DENSITY, number_of_convective_modes=3)
        np.testing.assert_allclose(tank.wave_numbers, [1.841184, 5.331443, 8.536316], atol=1.0e-6)
        z = H * (np.arange(400) + 0.5) / 400
        # Integrals of the pressure in the wall
        mass, height, _ = tank.GetImpulsiveMass()
        pressure = tank.CalculateImpulsivePressure(R, z)
        self.assertAlmostEqual(math.pi * R * pressure.mean() * H / mass, 1.0, 3)
        self.assertAlmostEqual(math.pi * R * (pressure * z).mean() * H / (mass * height), 1.0, 3)
        for mode in range(3):
            mass, height, _ = tank.GetConvectiveMass(mode)
            pressure = tank.CalculateConvectivePressure(R, z, mode)
            self.assertAlmostEqual(math.pi * R * pressure.mean() * H / mass, 1.0, 3)
            self.assertAlmostEqual(math.pi * R * (pressure * z).mean() * H / (mass * height), 1.0, 3)
        self.assertAlmostEqual(tank.CalculateConvectivePressure(R, H).item() / (0.837 * DENSITY * R), 1.0, 3)
        self.assertAlmostEqual(tank.CalculateWaveHeight(1.0) / (0.837 * R / 9.81), 1.0, 3)
        # The bottom and the wall are continuous, and there is no pressure in the axis
        for function in (tank.CalculateImpulsivePressure, tank.CalculateConvectivePressure):
            self.assertAlmostEqual(function(R * (1.0 - 1.0e-7), 0.0).item() / function(R, 0.0).item(), 1.0, 5)
            self.assertAlmostEqual(function(0.0, 0.0).item(), 0.0, 9)
        # A shape with the value 1 is the rigid one, and its participation is 1
        np.testing.assert_allclose(tank.CalculateImpulsivePressure(R, z, lambda height: 1.0), tank.CalculateImpulsivePressure(R, z), rtol=1.0e-9)
        self.assertAlmostEqual(tank.CalculateParticipation(lambda height: 1.0, 78.0), 1.0, 9)
        self.assertGreater(tank.CalculateParticipation(lambda height: height / H), 1.0)
        # The size of the shape does not change the product
        values = [tank.CalculateParticipation(lambda height, f=f: f * height) * tank.CalculateImpulsivePressure(R, 1.0, lambda height, f=f: f * height).item() for f in (1.0, 3.0)]
        self.assertAlmostEqual(*values, 8)

    def test_laplace(self):
        """Finite differences of the potential of a wall with a linear motion"""
        number = 60
        h = R / number
        r, rows, columns = h * np.arange(number + 1), number + 1, number + 1 # H = R
        matrix, vector = np.zeros((rows * columns,) * 2), np.zeros(rows * columns)
        index = lambda i, j: i * columns + j
        for i in range(rows):
            for j in range(columns):
                k = index(i, j)
                if i == 0 or j == number: matrix[k, k] = 1.0
                elif i == number: # Normal derivative, of second order
                    matrix[k, [index(i, j), index(i - 1, j), index(i - 2, j)]] = 1.5 / h, -2.0 / h, 0.5 / h
                    vector[k] = DENSITY * j / number
                else:
                    below = index(i, j - 1) if j > 0 else index(i, 1)
                    matrix[k, k] -= 4.0 + (h / r[i])**2
                    matrix[k, index(i + 1, j)] += 1.0 + 0.5 * h / r[i]
                    matrix[k, index(i - 1, j)] += 1.0 - 0.5 * h / r[i]
                    matrix[k, index(i, j + 1)] += 1.0
                    matrix[k, below] += 1.0
        solution = np.linalg.solve(matrix, vector).reshape(rows, columns)
        z = h * np.arange(columns)
        pressure = LiquidTank(R, R, DENSITY).CalculateImpulsivePressure(R, z, lambda height: height / R)
        # Next to the surface the slope is infinite, because the motion of the wall is not zero there, and the differences are not exact
        np.testing.assert_allclose(solution[number, :-4], pressure[:-4], atol=0.01 * pressure.max())
        np.testing.assert_allclose(solution[:, 0], LiquidTank(R, R, DENSITY).CalculateImpulsivePressure(r, 0.0, lambda height: height / R), atol=0.01 * pressure.max())

    def test_resultants(self):
        """Forces in the conditions, for any side of the normals and any axis"""
        angle = 0.7
        tilt = np.array([[1.0, 0.0, 0.0], [0.0, 0.0, -1.0], [0.0, 1.0, 0.0]]) # The vertical is -Y
        for reverse, rotation in ((False, np.eye(3)), (True, np.eye(3)), (False, tilt)):
            model, model_part = _create_tank(reverse, tilt=rotation)
            others = {"extra" : {"vertical_direction" : list(rotation[:, 2])}, "direction" : [float(value) for value in rotation @ [math.cos(angle), math.sin(angle), 0.3]]}
            process = _process(model, **others)
            variable, other = (KM.NEGATIVE_FACE_PRESSURE, KM.POSITIVE_FACE_PRESSURE) if reverse else (KM.POSITIVE_FACE_PRESSURE, KM.NEGATIVE_FACE_PRESSURE)
            self.assertEqual(process.variable.Name(), variable.Name())
            weight = DENSITY * 9.81 * math.pi * R**2 * H
            force, moment = _resultant(model_part)
            np.testing.assert_allclose(rotation.T @ force, [0.0, 0.0, -weight], atol=0.01 * weight)
            np.testing.assert_allclose(moment, 0.0, atol=1.0e-6 * weight * R)
            # Only impulsive, and only convective
            for accelerations in ({"horizontal_ground" : 2.0}, {"convective" : 0.5}, {"horizontal_ground" : 2.0, "impulsive" : 5.0}):
                process = _process(model, **others, accelerations=accelerations, hydrostatic_factor=0.0)
                force, moment = (rotation.T @ value for value in _resultant(model_part))
                shear, _, overturning = process.GetResultants()
                np.testing.assert_allclose(force, [shear * math.cos(angle), shear * math.sin(angle), 0.0], atol=0.02 * shear)
                np.testing.assert_allclose(moment, [-overturning * math.sin(angle), overturning * math.cos(angle), 0.0], atol=0.02 * overturning)

    def test_process(self):
        """Parts, combination, tables of time and file"""
        name = "tank_pressures.txt"
        self.addCleanup(lambda: os.path.exists(name) and os.remove(name))
        model, model_part = _create_tank(divisions=(16, 12), wall_height=1.2 * H)
        accelerations = {"horizontal_ground" : 3.0, "vertical_ground" : 2.0, "impulsive" : [[1.0, 2.0], [5.0, 8.0], [50.0, 3.0]], "impulsive_frequency" : 5.0, "convective" : [[0.1, 0.1], [0.5, 1.0], [5.0, 9.0]], "breathing" : 4.0}
        process = _process(model, accelerations=accelerations, output_file_name=name, hydrostatic_factor=[[0.0, 0.0], [1.0, 1.0]], seismic_factor=[[1.0, 0.0], [2.0, 1.0]])
        data = np.loadtxt(name)
        parts = {key : data[:, 4 + i] for i, key in enumerate(("hydrostatic", "rigid_impulsive", "flexible_impulsive", "convective", "vertical", "breathing", "plus", "minus"))}
        cosine = np.divide(data[:, 1], np.hypot(data[:, 1], data[:, 2]), out=np.zeros(len(data)), where=np.hypot(data[:, 1], data[:, 2]) > 1.0e-9)
        np.testing.assert_allclose(parts["flexible_impulsive"], 5.0 / 3.0 * parts["rigid_impulsive"], atol=1.0e-4)
        horizontal = np.sign(cosine) * np.sqrt((parts["rigid_impulsive"] + parts["flexible_impulsive"])**2 + parts["convective"]**2)
        for sign, key in ((0.4, "plus"), (-0.4, "minus")): np.testing.assert_allclose(parts[key], parts["hydrostatic"] + horizontal + sign * (parts["vertical"] + parts["breathing"]), atol=1.0e-2)
        # Antisymmetric and symmetric fields, and dry wall
        opposite = [np.argmin(np.abs(data[:, 1] + row[1]) + np.abs(data[:, 2] - row[2]) + np.abs(data[:, 3] - row[3])) for row in data]
        np.testing.assert_allclose(horizontal[opposite], -horizontal, atol=1.0e-2)
        np.testing.assert_allclose(parts["breathing"][opposite], parts["breathing"], atol=1.0e-4)
        self.assertEqual(np.abs(data[data[:, 3] > H + 1.0e-6][:, 4:]).max(), 0.0)
        # The convective acceleration is the one of the spectrum
        frequency = process.tank.GetConvectiveFrequency()
        self.assertAlmostEqual(frequency, math.sqrt(9.81 * 1.841184 / R * math.tanh(1.841184)) / (2.0 * math.pi), 6)
        self.assertAlmostEqual(process.GetAcceleration("convective", frequency), math.exp(np.interp(math.log(frequency), np.log([0.1, 0.5, 5.0]), np.log([0.1, 1.0, 9.0]))), 9)
        for time, static, seismic in ((0.5, 0.5, 0.0), (1.5, 1.0, 0.5), (2.0, 1.0, 1.0)):
            model_part.ProcessInfo[KM.TIME] = time
            process.ExecuteInitializeSolutionStep()
            values = [node.GetSolutionStepValue(KM.POSITIVE_FACE_PRESSURE) for node in model_part.Nodes]
            np.testing.assert_allclose(values, static * parts["hydrostatic"] + seismic * (parts["plus"] - parts["hydrostatic"]), atol=1.0e-2)
        # A rigid tank does not have the flexible parts
        process = _process(model, accelerations={"horizontal_ground" : 3.0, "impulsive" : 3.0, "vertical_ground" : 2.0, "breathing" : 2.0}, wall_shape=[[0.0, 0.0], [1.0, 1.0]])
        self.assertEqual(np.abs(process.parts["flexible_impulsive"]).max(), 0.0)
        self.assertEqual(np.abs(process.parts["breathing"]).max(), 0.0)

    def test_errors(self):
        model, model_part = _create_tank(divisions=(8, 4))
        with self.assertRaisesRegex(Exception, "is vertical"): _process(model, direction=[0.0, 0.0, 1.0])
        with self.assertRaisesRegex(Exception, "impulsive_frequency"): _process(model, accelerations={"impulsive" : [[1.0, 1.0]]})
        with self.assertRaisesRegex(Exception, "not in the wall"): _process(model, extra={"bottom_centre" : [0.0, 1.0, 0.0]})
        model_part.CreateNewCondition("SurfaceLoadCondition3D4N", 1000, [node.Id for node in model_part.Conditions[1].GetNodes()][::-1], model_part.Properties[1])
        with self.assertRaisesRegex(Exception, "out of it"): _process(model)


if __name__ == '__main__':
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
