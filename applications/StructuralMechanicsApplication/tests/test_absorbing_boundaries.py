import json
import math

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.kratos_utilities import DeleteFileIfExisting
from KratosMultiphysics.python_linear_solver_factory import ConstructSolver
from KratosMultiphysics.StructuralMechanicsApplication.absorbing_boundary_process import AbsorbingBoundaryProcess
from KratosMultiphysics.StructuralMechanicsApplication.incident_wave_process import IncidentWaveProcess
from KratosMultiphysics.StructuralMechanicsApplication.perfectly_matched_layer_process import PerfectlyMatchedLayerProcess
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis
from KratosMultiphysics.StructuralMechanicsApplication.seismic.free_field import CalculateHalfSpaceWaves, CreateFreeFieldMotion, ElasticSoil, ElasticSoilColumn
from KratosMultiphysics.StructuralMechanicsApplication.seismic.accelerogram import Accelerogram

# Velocities of 200 and 374.2 m/s
SOIL = {"DENSITY" : 2000.0, "YOUNG_MODULUS" : 2.08e8, "POISSON_RATIO" : 0.3}


def _parameters(**settings):
    return KM.Parameters(json.dumps(settings))


def _create_mesh(coordinates, materials=((math.inf, SOIL),), get_parts=lambda center: [], only_mesh=False):
    """Mesh of quadrilaterals or hexahedra. The materials are pairs (level of the top, properties), and the sides X0, X1, Y0... have conditions without loads"""
    dimension, shape = len(coordinates), [len(values) for values in coordinates]
    model = KM.Model()
    model_part = model.CreateModelPart("Soil")
    if not only_mesh:
        for variable in (KM.DISPLACEMENT, KM.VELOCITY, KM.ACCELERATION, KM.REACTION, KM.VOLUME_ACCELERATION, KM.FORCE_RESIDUAL, SMA.MIDDLE_VELOCITY): model_part.AddNodalSolutionStepVariable(variable)
    model_part.SetBufferSize(2)
    model_part.ProcessInfo[KM.DOMAIN_SIZE] = dimension
    index = lambda position: 1 + int(np.ravel_multi_index(position, shape))
    for position in np.ndindex(*shape): model_part.CreateNewNode(index(position), *[float(coordinates[d][position[d]]) if d < dimension else 0.0 for d in range(3)])
    for i, (_, values) in enumerate(materials):
        properties = model_part.CreateNewProperties(i + 1)
        for name, value in values.items(): properties[KM.KratosGlobals.GetVariable(name)] = value
        properties[KM.CONSTITUTIVE_LAW] = SMA.LinearElasticPlaneStrain2DLaw() if dimension == 2 else SMA.LinearElastic3DLaw()
    square = ((0, 0), (1, 0), (1, 1), (0, 1))
    corners = square if dimension == 2 else [corner + (k,) for k in (0, 1) for corner in square]
    parts = {}
    for number, cell in enumerate(np.ndindex(*[size - 1 for size in shape])):
        center = [0.5 * (coordinates[d][cell[d]] + coordinates[d][cell[d] + 1]) for d in range(dimension)]
        properties = next(i + 1 for i, (top, _) in enumerate(materials) if center[-1] < top)
        model_part.CreateNewElement("SmallDisplacementElement{}".format("2D4N" if dimension == 2 else "3D8N"), number + 1, [index(tuple(np.add(cell, corner))) for corner in corners], model_part.Properties[properties])
        for part in get_parts(center): parts.setdefault(part, []).append(number + 1)
    for name, elements in parts.items():
        part = model_part.CreateSubModelPart(name)
        part.AddNodes(sorted({node.Id for i in elements for node in model_part.GetElement(i).GetNodes()}))
        part.AddElements(elements)
    number = 0
    for axis in range(dimension):
        others = [d for d in range(dimension) if d != axis]
        for end in (0, 1):
            part = model_part.CreateSubModelPart("{}{}".format("XYZ"[axis], end))
            faces = []
            for cell in np.ndindex(*[shape[d] - 1 for d in others]):
                face = []
                for corner in ((0,), (1,)) if dimension == 2 else square:
                    position = [0] * dimension
                    position[axis] = end * (shape[axis] - 1)
                    for d, i, c in zip(others, cell, corner): position[d] = i + c
                    face.append(index(tuple(position)))
                faces.append(face)
            part.AddNodes(sorted({i for face in faces for i in face}))
            for face in faces:
                number += 1
                part.CreateNewCondition("LineCondition2D2N" if dimension == 2 else "SurfaceCondition3D4N", number, face, model_part.Properties[1])
    if only_mesh: return model, model_part
    for axis in "XYZ": KM.VariableUtils().AddDof(KM.KratosGlobals.GetVariable("DISPLACEMENT_" + axis), KM.KratosGlobals.GetVariable("REACTION_" + axis), model_part)
    if dimension == 2: KM.VariableUtils().ApplyFixity(KM.DISPLACEMENT_Z, True, model_part.Nodes)
    return model, model_part


def _absorb(model, sides, **settings):
    for side in sides: AbsorbingBoundaryProcess(model, _parameters(model_part_name="Soil." + side, **settings)).ExecuteInitialize()


def _incident(model, sides, motion):
    processes = [IncidentWaveProcess(model, _parameters(model_part_name="Soil." + side)) for side in sides]
    for process in processes: process.SetMotion(motion)
    return processes


def _create_strategy(model_part, kind="implicit", alpha=0.0):
    if kind == "explicit":
        strategy = SMA.MechanicalExplicitStrategy(model_part, SMA.ExplicitCentralDifferencesScheme(1.0, 0.3, 0.0), True, False, False)
        strategy.SetRebuildLevel(0)
        return strategy
    scheme = KM.ResidualBasedIncrementalUpdateStaticScheme() if kind == "static" else KM.ResidualBasedBossakDisplacementScheme(alpha)
    builder = KM.ResidualBasedBlockBuilderAndSolver(ConstructSolver(KM.Parameters("""{"solver_type" : "skyline_lu_factorization"}""")))
    if kind == "nonlinear": return KM.ResidualBasedNewtonRaphsonStrategy(model_part, scheme, KM.DisplacementCriteria(1.0e-7, 1.0e-12), builder, 20, True, False, True)
    return KM.ResidualBasedLinearStrategy(model_part, scheme, builder, True, False, False, False)


def _run(model_part, time_step, end_time, processes=(), probe=None, kind="implicit", alpha=0.0, start_time=0.0):
    """"probe" is a function of the time"""
    model_part.ProcessInfo[KM.DELTA_TIME] = time_step
    model_part.ProcessInfo[KM.COMPUTE_LUMPED_MASS_MATRIX] = kind == "explicit"
    strategy = _create_strategy(model_part, kind, alpha)
    strategy.SetEchoLevel(0)
    strategy.Check()
    strategy.Initialize()
    for process in processes: process.ExecuteBeforeSolutionLoop()
    results, time = [], start_time
    while time < end_time - 1.0e-9:
        time += time_step
        model_part.CloneTimeStep(time)
        model_part.ProcessInfo[KM.STEP] += 1
        for process in processes: process.ExecuteInitializeSolutionStep()
        strategy.Solve()
        if probe is not None: results.append(probe(time))
    return np.array(results)


class _Load:
    """Function that is called at the beginning of each step"""
    def __init__(self, function): self.function = function
    def ExecuteBeforeSolutionLoop(self): pass
    def ExecuteInitializeSolutionStep(self): self.function()


def _ricker(frequency, time_step):
    times = np.arange(int(2.4 / frequency / time_step) + 1) * time_step
    values = (math.pi * frequency * (times - 1.2 / frequency))**2
    return (1.0 - 2.0 * values) * np.exp(-values)


def _velocity_error(nodes, motion):
    """The largest difference with the motion, and the largest velocity of the motion"""
    points = [KM.Array3([node.X0, node.Y0, node.Z0]) for node in nodes]

    def probe(time):
        values = np.array([node.GetSolutionStepValue(KM.VELOCITY) for node in nodes])
        exact = np.array([motion.Calculate(point, time)[1] for point in points])
        return np.abs(values - exact).max(), np.abs(exact).max()
    return probe


class TestAbsorbingBoundaries(KratosUnittest.TestCase):

    def test_condition_matrices(self):
        """Total impedance and stiffness of each geometry, with a saturated soil"""
        density, fluid, thickness = SOIL["DENSITY"], 3.0e9, 20.0
        soil = ElasticSoil(density, SOIL["YOUNG_MODULUS"], SOIL["POISSON_RATIO"], fluid)
        self.assertAlmostEqual(soil.pressure_velocity, math.sqrt(374.16573867739413**2 + fluid / density), 6)
        points = {"2D2N" : [(0, 0), (1, 0)], "2D3N" : [(0, 0), (1, 0), (0.5, 0)], "3D3N" : [(0, 0), (1, 0), (0, 1)], "3D4N" : [(0, 0), (1, 0), (1, 1), (0, 1)], "3D6N" : [(0, 0), (1, 0), (0, 1), (0.5, 0), (0.5, 0.5), (0, 0.5)],
            "3D8N" : [(0, 0), (1, 0), (1, 1), (0, 1), (0.5, 0), (1, 0.5), (0.5, 1), (0, 0.5)], "3D9N" : [(0, 0), (1, 0), (1, 1), (0, 1), (0.5, 0), (1, 0.5), (0.5, 1), (0, 0.5), (0.5, 0.5)]}
        for name, coordinates in points.items():
            dimension = int(name[0])
            model_part = KM.Model().CreateModelPart("Test")
            model_part.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
            # In the line the normal is Y, and in the surfaces it is Z
            for i, (x, y) in enumerate(coordinates): model_part.CreateNewNode(i + 1, 2.0 * x, 3.0 * y, 0.0)
            properties = model_part.CreateNewProperties(1)
            for key, value in SOIL.items(): properties[KM.KratosGlobals.GetVariable(key)] = value
            properties[SMA.ABSORBING_BOUNDARY_FLUID_MODULUS] = fluid
            condition = model_part.CreateNewCondition("AbsorbingBoundaryCondition" + name, 1, list(range(1, len(coordinates) + 1)), properties)
            condition.SetValue(SMA.ABSORBING_BOUNDARY_THICKNESS, thickness)
            damping, stiffness = KM.Matrix(), KM.Matrix()
            condition.CalculateDampingMatrix(damping, model_part.ProcessInfo)
            condition.CalculateLeftHandSide(stiffness, model_part.ProcessInfo)
            area = {"2D" : 2.0}.get(name[:2], 3.0 if name in ("3D3N", "3D6N") else 6.0)
            for matrix, normal, tangent in ((damping, density * soil.pressure_velocity, density * soil.shear_velocity), (stiffness, (soil.lame + 2.0 * soil.mu) / thickness, soil.mu / thickness)):
                matrix = np.array(matrix)
                np.testing.assert_allclose(matrix, matrix.T, atol=1.0e-9 * normal)
                for a in range(dimension):
                    for b in range(dimension):
                        expected = 0.0 if a != b else area * (normal if a == dimension - 1 else tangent)
                        self.assertAlmostEqual(matrix[a::dimension, b::dimension].sum() / normal, expected / normal, 9)

    def test_pulse_in_column(self):
        """A pulse that goes down from the surface leaves the column, with the implicit and the explicit schemes"""
        height, size, width = 50.0, 1.0, 1.0
        for kind, time_step in (("implicit", 1.5e-3), ("explicit", 5.0e-4)):
            for axis, velocity in ((0, 200.0), (1, 374.16573867739413)):
                model, model_part = _create_mesh([np.array([0.0, width]), np.linspace(0.0, height, int(height / size) + 1)])
                _absorb(model, ["Y0"])
                # Only one direction
                KM.VariableUtils().ApplyFixity((KM.DISPLACEMENT_Y, KM.DISPLACEMENT_X)[axis], True, model_part.Nodes)
                conditions = [model_part.CreateNewCondition("PointLoadCondition2D1N", 1000 + node.Id, [node.Id], model_part.Properties[1]) for node in model_part.GetSubModelPart("Y1").Nodes]
                frequency = 8.0
                pulse = lambda time: math.sin(math.pi * frequency * time)**2 if time < 1.0 / frequency else 0.0

                def load():
                    value = [0.0, 0.0, 0.0]
                    value[axis] = 500.0 * pulse(model_part.ProcessInfo[KM.TIME])
                    for condition in conditions: condition.SetValue(SMA.POINT_LOAD, KM.Array3(value))
                top = next(iter(model_part.GetSubModelPart("Y1").Nodes))
                velocities = _run(model_part, time_step, 2.2 * height / velocity + 1.0 / frequency, [_Load(load)], lambda time: top.GetSolutionStepValue(KM.VELOCITY)[axis], kind)
                with self.subTest(kind=kind, axis=axis):
                    # The velocity of the soil is the traction divided by the impedance
                    self.assertAlmostEqual(velocities.max() * SOIL["DENSITY"] * velocity / 1000.0, 1.0, delta=0.02)
                    last = velocities[int((1.0 / frequency + 0.02) / time_step):]
                    self.assertGreater(len(last), 50)
                    self.assertLess(np.abs(last).max(), 0.01 * velocities.max())

    def test_incident_waves(self):
        """Waves with and without angle in a half-space. All the absorbing sides have the same formula, and in the surface the vertical shear wave has two times the incident motion"""
        soil = ElasticSoil(SOIL["DENSITY"], SOIL["YOUNG_MODULUS"], SOIL["POISSON_RATIO"])
        for wave, angle, amplification in (("SV", 0.0, 2.0), ("P", 0.0, 2.0), ("SV", 20.0, None), ("P", 40.0, None)):
            polarizations, slownesses = CalculateHalfSpaceWaves(soil, wave, angle)
            self.assertAlmostEqual(np.linalg.norm(polarizations[0]), 1.0)
            errors = []
            for size, time_step in ((5.0, 5.0e-3), (2.5, 2.5e-3)):
                model, model_part = _create_mesh([np.arange(0.0, 40.1, size), np.arange(0.0, 30.1, size)])
                sides = ["X0", "X1", "Y0"]
                _absorb(model, sides)
                acceleration = _ricker(4.0, time_step)
                motion = SMA.PlaneWavesMotion(KM.Matrix(polarizations), KM.Matrix(slownesses), KM.Array3([0.0, 30.0, 0.0]), time_step, KM.Vector(acceleration), 0.2)
                history = _run(model_part, time_step, 1.0, _incident(model, sides, motion), _velocity_error(list(model_part.Nodes)[::3], motion))
                errors.append(history[:, 0].max() / history[:, 1].max())
                if amplification is not None:
                    incident = np.abs(np.cumsum(0.5 * (acceleration[1:] + acceleration[:-1])) * time_step).max()
                    self.assertAlmostEqual(history[:, 1].max() / incident, amplification, delta=0.01)
            with self.subTest(wave=wave, angle=angle):
                self.assertLess(errors[1], 0.04)
                self.assertLess(errors[1], 0.35 * errors[0])

    def test_incident_wave_3d(self):
        """Oblique wave with an azimuth in a block"""
        soil = ElasticSoil(SOIL["DENSITY"], SOIL["YOUNG_MODULUS"], SOIL["POISSON_RATIO"])
        for wave in ("P", "SH"):
            polarizations, slownesses = CalculateHalfSpaceWaves(soil, wave, 25.0, 2, 30.0)
            model, model_part = _create_mesh([np.linspace(0.0, 10.0, 5), np.linspace(0.0, 10.0, 5), np.linspace(0.0, 10.0, 5)])
            sides = ["X0", "X1", "Y0", "Y1", "Z0"]
            _absorb(model, sides)
            motion = SMA.PlaneWavesMotion(KM.Matrix(polarizations), KM.Matrix(slownesses), KM.Array3([0.0, 0.0, 10.0]), 4.0e-3, KM.Vector(_ricker(5.0, 4.0e-3)), 0.08)
            history = _run(model_part, 4.0e-3, 0.5, _incident(model, sides, motion), _velocity_error(list(model_part.Nodes)[::4], motion))
            self.assertLess(history[:, 0].max(), 0.03 * history[:, 1].max())

    def _create_layered_soil(self, get_parts=lambda center: []):
        materials = ((16.0, {"DENSITY" : 2200.0, "YOUNG_MODULUS" : 2200.0 * 400.0**2 * 2.6, "POISSON_RATIO" : 0.3}), (math.inf, {"DENSITY" : 1800.0, "YOUNG_MODULUS" : 1800.0 * 150.0**2 * 2.8, "POISSON_RATIO" : 0.4}))
        model, model_part = _create_mesh([np.linspace(0.0, 40.0, 17), np.linspace(0.0, 30.0, 16)], materials, get_parts)
        _absorb(model, ["X0", "X1", "Y0"])
        time_step = 2.5e-3
        acceleration = _ricker(4.0, time_step)
        function = lambda time: float(np.interp(time, time_step * np.arange(len(acceleration)), acceleration, 0.0, 0.0))
        motion = ElasticSoilColumn.FromBoundary(model["Soil.X0"]).Calculate(time_step, [function, lambda time: 0.5 * function(time), None], 1.0)
        return model, model_part, motion, time_step

    def test_layered_site(self):
        """A flat site with layers works as a column in all its points"""
        model, model_part, motion, time_step = self._create_layered_soil()
        sides = ["X0", "X1", "Y0"]
        history = _run(model_part, time_step, 0.9, _incident(model, sides, motion), _velocity_error(list(model_part.Nodes)[::3], motion))
        self.assertLess(history[:, 0].max(), 0.02 * history[:, 1].max())

    def test_domain_reduction(self):
        """Without structure there is no motion out of the layer, and inside it is the one of the site"""
        def get_parts(center):
            x, y = center
            if 12.5 < x < 27.5 and y > 14.0: return ["Interior"]
            return ["Layer"] if 10.0 < x < 30.0 and y > 12.0 else []
        for alpha, tolerances in ((0.0, (2.0e-3, 1.0e-8)), (-0.1, (3.0e-3, 2.0e-3))):
            model, model_part, motion, time_step = self._create_layered_soil(get_parts)
            process = IncidentWaveProcess(model, _parameters(model_part_name="Soil.Layer", method="domain_reduction", interior_model_part_name="Soil.Interior"))
            process.SetMotion(motion)
            ids = {node.Id for node in model["Soil.Interior"].Nodes}
            inside, outside = [[node for node in model_part.Nodes if (node.Id in ids) == is_inside] for is_inside in (True, False)]
            inside_error = _velocity_error(inside, motion)
            history = _run(model_part, time_step, 0.9, [process], lambda time: (*inside_error(time), np.abs([node.GetSolutionStepValue(KM.VELOCITY) for node in outside]).max()), alpha=alpha)
            self.assertLess(history[:, 0].max(), tolerances[0] * history[:, 1].max())
            self.assertLess(history[:, 2].max(), tolerances[1] * history[:, 1].max())

    def test_soil_column(self):
        """Transfer function of a uniform layer over an elastic bedrock, and frequencies with a rigid one"""
        layer, bedrock = ElasticSoil.FromVelocities(1800.0, 150.0, 300.0), ElasticSoil.FromVelocities(2200.0, 600.0, 1200.0)
        column = ElasticSoilColumn.FromLayers([(0.0, layer)], 30.0, bedrock, 0.5)
        np.testing.assert_allclose(column.CalculateFrequencies(3), [1.25, 3.75, 6.25], rtol=1.0e-3)
        np.testing.assert_allclose(column.CalculateFrequencies(1, 1), [2.5], rtol=1.0e-3)
        # Resonance: the amplification of the outcrop motion is the ratio of the impedances
        frequency, time_step = 1.25, 5.0e-3
        column.Calculate(time_step, [lambda time: math.sin(2.0 * math.pi * frequency * time), None, None], 12.0)
        surface = np.abs(column.results[2][-200:, -3]).max()
        self.assertAlmostEqual(surface / 2.0 / ((2200.0 * 600.0) / (1800.0 * 150.0)), 1.0, delta=0.01)

    def test_static_state(self):
        """After a static stage with fixed supports, the reactions hold the weight. A pulse moves the soil around that state, and the springs return it"""
        model, model_part = _create_mesh([np.linspace(0.0, 10.0, 5), np.linspace(0.0, 10.0, 5)])
        KM.VariableUtils().SetVariable(KM.VOLUME_ACCELERATION, KM.Array3([0.0, -10.0, 0.0]), model_part.Nodes)
        for side, variables in (("X0", [KM.DISPLACEMENT_X]), ("X1", [KM.DISPLACEMENT_X]), ("Y0", [KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y])):
            for variable in variables: KM.VariableUtils().ApplyFixity(variable, True, model["Soil." + side].Nodes)
        _run(model_part, 1.0, 1.0, kind="static")
        static = np.array([node.GetSolutionStepValue(KM.DISPLACEMENT) for node in model_part.Nodes])
        soil = ElasticSoil(SOIL["DENSITY"], SOIL["YOUNG_MODULUS"], SOIL["POISSON_RATIO"])
        self.assertAlmostEqual(static.min() / (-0.5 * soil.density * 10.0 * 10.0**2 / (soil.lame + 2.0 * soil.mu)), 1.0, 6)

        # One process for all the boundary, because the nodes of the corners are in two sides
        boundary = model_part.CreateSubModelPart("Boundary")
        for side in ("X0", "X1", "Y0"):
            part = model["Soil." + side]
            boundary.AddNodes([node.Id for node in part.Nodes])
            boundary.AddConditions([condition.Id for condition in part.Conditions])
        process = AbsorbingBoundaryProcess(model, _parameters(model_part_name="Soil.Boundary", spring_thickness=10.0, release_supports=True))
        process.ExecuteInitialize()
        force = model_part.CreateNewCondition("PointLoadCondition2D1N", 1000, [13], model_part.Properties[1])
        force.SetValue(SMA.POINT_LOAD, KM.Array3([0.0, 0.0, 0.0]))
        probe = lambda time: np.abs(np.array([node.GetSolutionStepValue(KM.DISPLACEMENT) for node in model_part.Nodes]) - static).max()

        class Process:
            def ExecuteBeforeSolutionLoop(self): process.ExecuteBeforeSolutionLoop()
            def ExecuteInitializeSolutionStep(self): pass
        history = _run(model_part, 0.01, 1.2, [Process()], probe, start_time=1.0)
        self.assertFalse(any(node.IsFixed(KM.DISPLACEMENT_X) or node.IsFixed(KM.DISPLACEMENT_Y) for node in model_part.Nodes))
        self.assertLess(history.max(), 1.0e-9 * np.abs(static).max())
        load = lambda: force.SetValue(SMA.POINT_LOAD, KM.Array3([1.0e5 if model_part.ProcessInfo[KM.TIME] < 1.25 else 0.0, 0.0, 0.0]))
        history = _run(model_part, 0.01, 4.2, [_Load(load)], probe, start_time=1.2)
        self.assertGreater(history.max(), 0.01 * np.abs(static).max())
        self.assertLess(history[-1], 1.0e-3 * history.max())

    def _run_point_load(self, kind, width, layers=0, end_time=0.8, size=5.0, scheme="implicit"):
        """Half-space with a vertical force in the surface"""
        extent = width + layers * size
        get_parts = lambda center: ["Layer"] if kind == "layer" and (abs(center[0]) > width or center[1] < -width) else []
        model, model_part = _create_mesh([np.arange(-extent, extent + 0.1, size), np.arange(-extent, 0.1, size)], get_parts=get_parts)
        if kind == "viscous": _absorb(model, ["X0", "X1", "Y0"])
        if kind == "layer": PerfectlyMatchedLayerProcess(model, _parameters(model_part_name="Soil.Layer", reflection=1.0e-2)).ExecuteInitialize()
        find = lambda x, y: next(node for node in model_part.Nodes if abs(node.X0 - x) + abs(node.Y0 - y) < 1.0e-6)
        force = model_part.CreateNewCondition("PointLoadCondition2D1N", 100000, [find(0.0, 0.0).Id], model_part.Properties[1])
        time_step = 8.0e-3 if scheme == "implicit" else 4.0e-3
        signal = _ricker(4.0, time_step)
        load = lambda: force.SetValue(SMA.POINT_LOAD, KM.Array3([0.0, 1.0e6 * float(np.interp(model_part.ProcessInfo[KM.TIME], time_step * np.arange(len(signal)), signal, 0.0, 0.0)), 0.0]))
        nodes = [find(20.0, 0.0), find(0.0, -25.0), find(30.0, -20.0)]
        return _run(model_part, time_step, end_time, [_Load(load)], lambda time: np.array([node.GetSolutionStepValue(KM.DISPLACEMENT) for node in nodes]).ravel(), kind=scheme)

    def test_perfectly_matched_layer(self):
        """A force in the surface of a half-space: the reference is a mesh whose boundaries are too far for the reflections. The layer is much better than the dampers, and it is stable"""
        for scheme in ("implicit", "explicit"):
            reference = self._run_point_load("fixed", 170.0, scheme=scheme)
            scale = np.abs(reference).max()
            viscous = np.abs(self._run_point_load("viscous", 40.0, scheme=scheme) - reference).max() / scale
            layer = np.abs(self._run_point_load("layer", 40.0, 6, scheme=scheme) - reference).max() / scale
            with self.subTest(scheme=scheme):
                self.assertGreater(viscous, 0.05)
                self.assertLess(layer, 0.02)
        history = self._run_point_load("layer", 40.0, 6, 16.0)
        self.assertLess(np.abs(history[-500:]).max(), 1.0e-4 * scale)

    def test_perfectly_matched_layer_matrices(self):
        """In 2D and 3D the left hand side is the derivative of the residual, and it is symmetric"""
        generator = np.random.default_rng(1)
        for dimension in (2, 3):
            model, model_part = _create_mesh([np.linspace(0.0, 2.0, 3)] * dimension, get_parts=lambda center: ["Layer"] if max(center) > 1.0 else [])
            PerfectlyMatchedLayerProcess(model, _parameters(model_part_name="Soil.Layer", stretching=1.0)).ExecuteInitialize()
            element = list(model["Soil.Layer"].Elements)[-1]
            self.assertIn("PerfectlyMatchedLayerElement", element.Info())
            process_info, time_step = model_part.ProcessInfo, 2.0e-3
            process_info[KM.DELTA_TIME] = time_step
            _create_strategy(model_part).Initialize()
            nodes, names = element.GetNodes(), [KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.DISPLACEMENT_Z][:dimension]

            def set_values(values):
                for i, node in enumerate(nodes):
                    for d, name in enumerate(names): node.SetSolutionStepValue(name, float(values[i * dimension + d]))

            def residual(values):
                set_values(values)
                result = KM.Vector()
                element.CalculateRightHandSide(result, process_info)
                return np.array(result)
            size = dimension * len(nodes)
            # Some steps, for the state
            scheme = KM.ResidualBasedIncrementalUpdateStaticScheme()
            for _ in range(3):
                set_values(generator.uniform(-1.0e-3, 1.0e-3, size))
                scheme.FinalizeSolutionStep(model_part, KM.CompressedMatrix(), KM.Vector(), KM.Vector())
            values = generator.uniform(-1.0e-3, 1.0e-3, size)
            matrix = KM.Matrix()
            residual(values)
            element.CalculateLeftHandSide(matrix, process_info)
            matrix = np.array(matrix)
            np.testing.assert_allclose(matrix, matrix.T, atol=1.0e-10 * np.abs(matrix).max())
            # The residual is linear in each step
            numeric = np.array([residual(values) - residual(values + 1.0e-3 * unit) for unit in np.eye(size)]).T / 1.0e-3
            np.testing.assert_allclose(numeric, matrix, atol=1.0e-8 * np.abs(matrix).max())
            # The coefficients of the inertia are positive
            for function in (element.CalculateMassMatrix, element.CalculateDampingMatrix):
                inertia = KM.Matrix()
                function(inertia, process_info)
                self.assertGreater(np.linalg.eigvalsh(np.array(inertia)).min(), 0.0)

    def test_restart(self):
        """The state of the layer and the forces of the conditions are in the restart files"""
        _, model_part = _create_mesh([np.linspace(0.0, 2.0, 3)] * 2)
        for node in model_part.Nodes:
            node.SetValue(SMA.PML_ATTENUATION, KM.Array3([50.0, 20.0, 0.0]))
            node.SetValue(SMA.PML_STRETCHING, KM.Array3([0.5, 0.0, 0.0]))
        KM.ReplaceElementsAndConditionsProcess(model_part, KM.Parameters("""{"element_name" : "PerfectlyMatchedLayerElement2D4N", "condition_name" : ""}""")).Execute()
        SMA.AbsorbingBoundaryUtility.CreateConditions(model_part.GetSubModelPart("Y0"), model_part)
        motion = SMA.PlaneWavesMotion(KM.Matrix(np.array([[1.0, 0.0, 0.0]])), KM.Matrix(np.array([[0.0, 0.005, 0.0]])), KM.Array3([0.0, 0.0, 0.0]), 0.01, KM.Vector([1.0] * 10))
        _run(model_part, 2.0e-3, 0.01, _incident({"Soil.Y0" : model_part.GetSubModelPart("Y0")}, ["Y0"], motion))
        serializer = KM.StreamSerializer()
        serializer.Save("Soil", model_part)
        loaded = KM.Model().CreateModelPart("Soil")
        serializer.Load("Soil", loaded)
        residuals = []
        for part in (model_part, loaded):
            residuals.append([])
            for entity in list(part.Elements) + [condition for condition in part.GetSubModelPart("Y0").Conditions if "Absorbing" in condition.Info()]:
                result = KM.Vector()
                entity.CalculateRightHandSide(result, part.ProcessInfo)
                residuals[-1].append(np.array(result))
        self.assertEqual(len(residuals[0]), 6)
        for a, b in zip(*residuals):
            self.assertGreater(np.abs(a).max(), 0.0)
            np.testing.assert_allclose(a, b, rtol=1.0e-12, atol=1.0e-12 * np.abs(a).max())

    def test_analysis(self):
        """The processes in a project, with the domain reduction and an absorbing boundary"""
        name = "absorbing_boundary_analysis"
        get_parts = lambda center: ["Interior"] if 6.0 < center[0] < 14.0 and center[1] > 6.0 else (["Layer"] if 4.0 < center[0] < 16.0 and center[1] > 4.0 else [])
        _, model_part = _create_mesh([np.linspace(0.0, 20.0, 11), np.linspace(0.0, 10.0, 6)], get_parts=get_parts, only_mesh=True)
        body = model_part.CreateSubModelPart("Body")
        body.AddNodes([node.Id for node in model_part.Nodes])
        body.AddElements([element.Id for element in model_part.Elements])
        process = lambda module, **settings: {"python_module" : module, "kratos_module" : "KratosMultiphysics.StructuralMechanicsApplication", "Parameters" : settings}
        soil = {"density" : SOIL["DENSITY"], "young_modulus" : SOIL["YOUNG_MODULUS"], "poisson_ratio" : SOIL["POISSON_RATIO"]}
        parameters = {
            "problem_data" : {"problem_name" : name, "parallel_type" : "OpenMP", "echo_level" : 0, "start_time" : 0.0, "end_time" : 0.35},
            "solver_settings" : {"solver_type" : "Dynamic", "model_part_name" : "Structure", "domain_size" : 2, "echo_level" : 0, "analysis_type" : "linear", "time_integration_method" : "implicit", "scheme_type" : "newmark",
                "rotation_dofs" : False, "model_import_settings" : {"input_type" : "mdpa", "input_filename" : name}, "material_import_settings" : {"materials_filename" : name + ".json"}, "time_stepping" : {"time_step" : 5.0e-3}},
            "processes" : {"soil" : [process("absorbing_boundary_process", model_part_name="Structure." + side) for side in ("X0", "X1", "Y0")] + [process("incident_wave_process", model_part_name="Structure.Layer",
                method="domain_reduction", interior_model_part_name="Structure.Interior", motion={"type" : "plane_wave", "wave_type" : "P", "angle" : 30.0, "soil" : soil, "accelerograms" : {"W" : name + ".txt"},
                "surface_point" : [0.0, 10.0, 0.0], "start_time" : 0.05})]}, "output_processes" : {}}
        materials = {"properties" : [{"model_part_name" : "Structure.Body", "properties_id" : 2, "Material" : {"constitutive_law" : {"name" : "LinearElasticPlaneStrain2DLaw"}, "Variables" : SOIL, "Tables" : {}}}]}
        with KratosUnittest.WorkFolderScope(".", __file__):
            try:
                KM.ModelPartIO(name, KM.IO.WRITE | KM.IO.SKIP_TIMER).WriteModelPart(model_part)
                with open(name + ".json", "w") as file: json.dump(materials, file)
                Accelerogram(5.0e-3, _ricker(4.0, 5.0e-3)).WriteTwoColumns(name + ".txt")
                simulation = StructuralMechanicsAnalysis(KM.Model(), KM.Parameters(json.dumps(parameters)))
                simulation.Run()
            finally:
                for extension in (".mdpa", ".json", ".txt", ".time"): DeleteFileIfExisting(name + extension)
        structure = simulation.model["Structure"]
        motion = next(item.motion for item in simulation._GetListOfProcesses() if hasattr(item, "motion"))
        inside = {node.Id for node in structure.GetSubModelPart("Interior").Nodes}
        time = structure.ProcessInfo[KM.TIME]
        scale = np.abs(motion.Calculate(KM.Array3([10.0, 10.0, 0.0]), time)[0]).max()
        self.assertGreater(scale, 1.0e-4)
        for node in structure.Nodes:
            exact = np.array(motion.Calculate(KM.Array3([node.X0, node.Y0, 0.0]), time)[0]) if node.Id in inside else np.zeros(3)
            self.assertLess(np.abs(np.array(node.GetSolutionStepValue(KM.DISPLACEMENT)) - exact).max(), 0.05 * scale)

    def test_settings(self):
        """The motions from the settings are the same as the ones created with the classes"""
        with KratosUnittest.WorkFolderScope(".", __file__):
            time_step, acceleration = 5.0e-3, _ricker(4.0, 5.0e-3)
            Accelerogram(time_step, acceleration).WriteTwoColumns("absorbing_boundary_record.txt")
            try:
                model, _ = _create_mesh([np.array([0.0, 2.0]), np.linspace(0.0, 10.0, 6)])
                _absorb(model, ["X0"])
                soil = ElasticSoil(SOIL["DENSITY"], SOIL["YOUNG_MODULUS"], SOIL["POISSON_RATIO"])
                column = CreateFreeFieldMotion(model, _parameters(type="soil_column", accelerograms={"X" : "absorbing_boundary_record.txt"}, side_model_part_name="Soil.X0", motion="outcrop", factor=2.0), time_step, 1.0)
                wave = CreateFreeFieldMotion(model, _parameters(type="plane_wave", accelerograms={"W" : "absorbing_boundary_record.txt"}, surface_point=[0.0, 10.0, 0.0], start_time=0.05,
                    soil={"density" : soil.density, "shear_velocity" : soil.shear_velocity, "pressure_velocity" : soil.pressure_velocity}), 0.0, 0.0)
            finally:
                DeleteFileIfExisting("absorbing_boundary_record.txt")
        # The height is the distance of 0.05 s
        values = np.array([[motion.Calculate(KM.Array3([0.0, y, 0.0]), time)[1][0] for time in np.arange(0.0, 0.8, 0.02) for y in (0.0, 4.0, 10.0)] for motion in (column, wave)])
        np.testing.assert_allclose(values[0], values[1], atol=0.01 * np.abs(values[1]).max())

    def test_errors(self):
        soil = ElasticSoil(SOIL["DENSITY"], SOIL["YOUNG_MODULUS"], SOIL["POISSON_RATIO"])
        with self.assertRaisesRegex(Exception, "critical one"): CalculateHalfSpaceWaves(soil, "SV", 40.0)
        with self.assertRaisesRegex(Exception, "must be \"P\""): CalculateHalfSpaceWaves(soil, "R", 0.0)
        model, model_part = _create_mesh([np.array([0.0, 1.0]), np.array([0.0, 1.0])])
        with self.assertRaisesRegex(Exception, "and not \"velocity\""): _absorb(model, ["Y0"], soil={"velocity" : 1.0})
        with self.assertRaisesRegex(Exception, "must be \"absorbing_boundary\""): IncidentWaveProcess(model, _parameters(model_part_name="Soil.Y0", method="other"))
        with self.assertRaisesRegex(Exception, "no absorbing conditions"): SMA.AbsorbingBoundaryUtility.ReleaseSupports(model["Soil.Y0"])


if __name__ == '__main__':
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
