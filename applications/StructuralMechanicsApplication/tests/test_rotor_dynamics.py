import math
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA

from KratosMultiphysics.StructuralMechanicsApplication.rotor_dynamics import RotorModel, CalculateRotatingFrameModes
from KratosMultiphysics.StructuralMechanicsApplication.rotor_process import Factory

E, RHO = 2.1e11, 7800.0


def _create_model_part(model, positions, dynamic=False):
    model_part = model.CreateModelPart("rotor")
    model_part.ProcessInfo[KM.DOMAIN_SIZE] = 3
    variables = [KM.DISPLACEMENT, KM.ROTATION, KM.REACTION, KM.REACTION_MOMENT, KM.VOLUME_ACCELERATION]
    if dynamic: variables += [KM.VELOCITY, KM.ACCELERATION, KM.ANGULAR_VELOCITY, KM.ANGULAR_ACCELERATION]
    for variable in variables: model_part.AddNodalSolutionStepVariable(variable)
    model_part.SetBufferSize(2)
    for i, x in enumerate(positions): model_part.CreateNewNode(i + 1, float(x), 0.0, 0.0)
    for axis in "XYZ":
        for name, reaction in (("DISPLACEMENT_", "REACTION_"), ("ROTATION_", "REACTION_MOMENT_")): KM.VariableUtils().AddDof(KM.KratosGlobals.GetVariable(name + axis), KM.KratosGlobals.GetVariable(reaction + axis), model_part)
    return model_part


def _add_beams(model_part, radius, density=RHO):
    properties = model_part.CreateNewProperties(1)
    area, inertia = math.pi * radius**2, math.pi * radius**4 / 4.0
    for variable, value in ((KM.YOUNG_MODULUS, E), (KM.POISSON_RATIO, 0.3), (KM.DENSITY, density), (SMA.CROSS_AREA, area), (SMA.I22, inertia), (SMA.I33, inertia), (SMA.TORSIONAL_INERTIA, 2.0 * inertia), (KM.CONSTITUTIVE_LAW, SMA.BeamConstitutiveLaw())): properties.SetValue(variable, value)
    for i in range(model_part.NumberOfNodes() - 1): model_part.CreateNewElement("CrLinearBeamElement3D2N", i + 1, [i + 1, i + 2], properties).Initialize(model_part.ProcessInfo)
    return area, inertia


def _fix(model_part, node_id, names):
    for name in names.split(): model_part.GetNode(node_id).Fix(KM.KratosGlobals.GetVariable({"U" : "DISPLACEMENT_", "R" : "ROTATION_"}[name[0]] + name[1]))


def _solve_steps(model_part, process, number_of_steps, delta_time):
    """Linear dynamics. Yields after each step"""
    strategy = KM.ResidualBasedLinearStrategy(model_part, SMA.StructuralDynamicsScheme(KM.Parameters("""{"method" : "newmark"}""")), KM.ResidualBasedBlockBuilderAndSolver(KM.SkylineLUFactorizationSolver()), False, True, False, False)
    strategy.SetEchoLevel(0)
    process.ExecuteInitialize()
    strategy.Initialize()
    strategy.Check()
    for step in range(1, number_of_steps + 1):
        model_part.CloneTimeStep(step * delta_time)
        model_part.ProcessInfo[KM.STEP] = step
        process.ExecuteInitializeSolutionStep()
        strategy.InitializeSolutionStep()
        strategy.Predict()
        strategy.SolveSolutionStep()
        strategy.FinalizeSolutionStep()
        process.ExecuteFinalizeSolutionStep()
        yield model_part.ProcessInfo[KM.TIME]


@KratosUnittest.skipIfApplicationsNotAvailable("LinearSolversApplication")
class TestRotorDynamics(KratosUnittest.TestCase):
    def _create_rigid_rotor(self, model, **kwargs):
        """One node, whose mass or inertia moves in two directions"""
        model_part = _create_model_part(model, [0.0], **kwargs)
        _fix(model_part, 1, "UX RX")
        return model_part

    def test_tilting_disc(self):
        """Thin disc on a spring for the tilt, with 10 Hz without rotation. At 50 turns per second, -0.990 and 100.990 Hz"""
        inertia, speed = 2.0, 100.0 * math.pi
        for axis in ((1.0, 0.0, 0.0), (0.6, 0.8, 0.0)):
            model = KM.Model()
            model_part = _create_model_part(model, [0.0])
            _fix(model_part, 1, "UX UY UZ")
            rotor = RotorModel(model_part, axis)
            stiffness = np.zeros((6, 6))
            stiffness[3:, 3:] = inertia * (20.0 * math.pi)**2 * (np.eye(3) + 30.0 * np.outer(rotor.axis, rotor.axis)) # The torsion has other frequency
            properties = model_part.CreateNewProperties(10)
            properties.SetValue(SMA.DISCRETE_STIFFNESS_MATRIX, KM.Matrix(stiffness))
            model_part.CreateNewElement("DiscreteElement3D1N", 10, [1], properties).Initialize(model_part.ProcessInfo)
            rotor.AddDisc(1, 1.0, inertia, 2.0 * inertia)
            modes = rotor.CalculateModes(speed, 3)
            whirls = rotor.CalculateWhirl(modes)
            lateral = np.abs(whirls) > 0.5
            np.testing.assert_allclose(modes.eigenvalues[lateral].imag / (2.0 * math.pi), (0.99019514, 100.99019514), rtol=1.0e-7)
            np.testing.assert_allclose(whirls[lateral], (-1.0, 1.0), atol=1.0e-8)

    def test_gyroscopic_matrix(self):
        """It is skew-symmetric, and zero for a translation. The moments of a tilt of all the shaft are the ones of a rigid body, also with shear deformation"""
        model = KM.Model()
        model_part = _create_model_part(model, [0.0, 0.7])
        area, inertia = _add_beams(model_part, 0.1)
        for shear_area in (0.0, 0.9 * area):
            properties = model_part.GetProperties(1)
            properties.SetValue(SMA.AREA_EFFECTIVE_Y, shear_area)
            properties.SetValue(SMA.AREA_EFFECTIVE_Z, shear_area)
            condition = model_part.CreateNewCondition("GyroscopicCondition3D2N", model_part.NumberOfConditions() + 1, [1, 2], properties)
            condition.SetValue(KM.ANGULAR_VELOCITY, KM.Array3([50.0, 0.0, 0.0]))
            matrix = KM.Matrix()
            condition.CalculateDampingMatrix(matrix, model_part.ProcessInfo)
            matrix = np.array(matrix)
            np.testing.assert_allclose(matrix, -matrix.T, atol=1.0e-12)
            tilt = np.array([0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.7, 0.0, 0.0, 0.0, 1.0]) # Velocity of rotation around Z
            forces = matrix @ tilt
            expected = -RHO * 2.0 * inertia * 0.7 * 50.0 # I_p (t' x w), t' = Z, w = X: direction Y, with the sign of the left side
            np.testing.assert_allclose(forces[:3] + forces[6:9], 0.0, atol=1.0e-10)
            np.testing.assert_allclose(forces[3:6] + forces[9:] + np.cross([0.7, 0.0, 0.0], forces[6:9]), [0.0, -expected, 0.0], atol=1.0e-10 * abs(expected))
            np.testing.assert_allclose(matrix @ np.array([0.0, 1.0, 1.0, 0.0, 0.0, 0.0] * 2), 0.0, atol=1.0e-10)

    def _create_shaft(self, model, number_of_elements=16, radius=0.1, length=4.0, density=RHO, dynamic=False):
        model_part = _create_model_part(model, np.linspace(0.0, length, number_of_elements + 1), dynamic)
        area, inertia = _add_beams(model_part, radius, density)
        _fix(model_part, 1, "UX UY UZ RX")
        _fix(model_part, number_of_elements + 1, "UY UZ")
        return model_part, area, inertia

    def test_campbell_diagram(self):
        """Shaft with two supports: for each wave number a,  E I a^4 - (rho A + rho I a^2) w^2 +- 2 rho I a^2 W w = 0"""
        model = KM.Model()
        model_part, area, inertia = self._create_shaft(model)
        rotor = RotorModel(model_part)
        rotor.AddShaft()
        speeds = np.linspace(0.0, 4000.0, 9)
        diagram = rotor.CalculateCampbell(speeds, 4)
        for row, speed in enumerate(speeds):
            for column, (number, sign) in enumerate(((1, -1.0), (1, 1.0), (2, -1.0), (2, 1.0))):
                wave = number * math.pi / 4.0
                mass = RHO * (area + inertia * wave**2)
                half = RHO * inertia * wave**2 * speed / mass
                exact = sign * half + math.sqrt(half**2 + E * inertia * wave**4 / mass)
                self.assertAlmostEqual(diagram.frequencies[row, column] * 2.0 * math.pi / exact, 1.0, delta=2.0e-3)
                self.assertAlmostEqual(diagram.whirls[row, column], sign, 5)
        self.assertLess(diagram.frequencies[-1, 0], diagram.frequencies[0, 0] * 0.99)
        self.assertLess(np.abs(diagram.damping_ratios).max(), 1.0e-8)
        self.assertIn("F", diagram.GetTable())

    def test_critical_speeds_and_unbalance(self):
        """Jeffcott rotor: a disc in the middle of a shaft almost without mass, with external damping"""
        model = KM.Model()
        model_part, _, inertia = self._create_shaft(model, 4, 0.05, 2.0, 1.0e-3)
        rotor = RotorModel(model_part)
        rotor.AddShaft()
        mass, stiffness, damping = 50.0, 48.0 * E * inertia / 8.0, 2000.0
        rotor.AddDisc(3, mass, 0.1, 0.2)
        rotor.AddBearing(3, np.zeros((2, 2)), damping * np.eye(2))
        natural = math.sqrt(stiffness / mass)
        speeds = np.array([0.3, 0.9, 1.0, 1.1, 3.0]) * natural
        response = rotor.CalculateUnbalanceResponse(speeds, [(3, mass * 1.0e-3, 0.4)])
        forward, backward = rotor.GetOrbit(response, 3)
        np.testing.assert_allclose(forward, mass * 1.0e-3 * speeds**2 / np.hypot(stiffness - mass * speeds**2, damping * speeds), rtol=1.0e-4)
        np.testing.assert_allclose(backward, 0.0, atol=1.0e-9)
        damped = natural * math.sqrt(1.0 - (damping / (2.0 * mass * natural))**2)
        critical = [speed for speed, whirl in rotor.FindCriticalSpeeds(2.0 * natural, number_of_modes=2) if whirl > 0.5]
        np.testing.assert_allclose(critical, [damped], rtol=1.0e-5)
        # Supports with different stiffness: the orbit is an ellipse, and the backward whirl is also excited
        rotor.AddBearing(3, np.diag([0.5 * stiffness, 0.0]))
        forward, backward = rotor.GetOrbit(rotor.CalculateUnbalanceResponse(speeds[:1], [(3, mass * 1.0e-3, 0.0)]), 3)
        amplitudes = [abs(mass * 1.0e-3 * speeds[0]**2 / (k - mass * speeds[0]**2 + 1.0j * damping * speeds[0])) for k in (1.5 * stiffness, stiffness)]
        self.assertGreater(backward[0], 0.05 * forward[0])
        self.assertAlmostEqual((forward[0] + backward[0]) / max(amplitudes), 1.0, 2)

    def test_stability_with_cross_coupled_bearing(self):
        """Mass m on a bearing with k, c and the coupled stiffness k_c = a W:  the limit is  k_c = c w, with w^2 = k / m"""
        model = KM.Model()
        model_part = self._create_rigid_rotor(model)
        _fix(model_part, 1, "RY RZ")
        rotor = RotorModel(model_part)
        mass, stiffness, damping, slope = 10.0, 4.0e5, 300.0, 0.8 * 300.0
        rotor.AddDisc(1, mass, 1.0, 2.0)
        rotor.AddBearing(1, table=[[speed, stiffness, slope * speed, -slope * speed, stiffness, damping, 0.0, 0.0, damping] for speed in (0.0, 1000.0)])
        speed, frequency = rotor.FindStabilityLimit(500.0, number_of_modes=2)
        self.assertAlmostEqual(speed, 250.0, delta=0.01)
        self.assertAlmostEqual(frequency, 200.0 / (2.0 * math.pi), 4)
        modes = rotor.CalculateModes(300.0, 2)
        unstable = np.argmax(modes.eigenvalues.real)
        self.assertGreater(rotor.CalculateWhirl(modes)[unstable], 0.99) # Forward, with a frequency below the speed
        self.assertIsNone(rotor.FindStabilityLimit(200.0, number_of_modes=2))

    def test_stability_with_damping_of_the_shaft(self):
        """The damping of the parts that turn is not stable over  w (1 + c_external / c_rotating)"""
        model = KM.Model()
        model_part, _, inertia = self._create_shaft(model, 4, 0.05, 2.0, 1.0e-3)
        rotor = RotorModel(model_part)
        factor, mass, stiffness = 2.0e-4, 50.0, 48.0 * E * inertia / 8.0
        rotor.AddShaft(damping_factor=factor)
        rotor.AddDisc(3, mass, 0.1, 0.2)
        natural = math.sqrt(stiffness / mass)
        # In the first mode the damping of the shaft is factor x stiffness
        rotor.AddBearing(3, np.zeros((2, 2)), 0.5 * factor * stiffness * np.eye(2))
        self.assertAlmostEqual(rotor.FindStabilityLimit(3.0 * natural, number_of_modes=2)[0] / natural, 1.5, 3)

    def test_acceleration_in_time(self):
        """Steady unbalance against the harmonic solution, with the process, and the gyroscopic moment in the time"""
        for speed in ("300.0", "300.0 + 0.0 * t"):
            model = KM.Model()
            model_part = self._create_rigid_rotor(model, dynamic=True)
            mass, stiffness, damping = 10.0, 4.0e5, 800.0
            inertia, tilt_stiffness, tilt_damping = 0.5, 3.0e4, 60.0
            properties = model_part.CreateNewProperties(3)
            properties.SetValue(SMA.DISCRETE_STIFFNESS_MATRIX, KM.Matrix(np.diag([0.0, 0.0, 0.0, 0.0, tilt_stiffness, tilt_stiffness])))
            properties.SetValue(SMA.DISCRETE_DAMPING_MATRIX, KM.Matrix(np.diag([0.0, 0.0, 0.0, 0.0, tilt_damping, tilt_damping])))
            model_part.CreateNewElement("DiscreteElement3D1N", 1, [1], properties).Initialize(model_part.ProcessInfo)
            shaft = model_part.CreateNewNode(2, 1.0, 0.0, 0.0) # A shaft without mass out of the disc, only because the process needs one
            for axis in "XYZ":
                for name, reaction in (("DISPLACEMENT_", "REACTION_"), ("ROTATION_", "REACTION_MOMENT_")): shaft.AddDof(KM.KratosGlobals.GetVariable(name + axis), KM.KratosGlobals.GetVariable(reaction + axis))
            _fix(model_part, 2, "UX UY UZ RX RY RZ")
            beam = model_part.CreateNewProperties(1)
            for variable, value in ((KM.YOUNG_MODULUS, 1.0e-3), (KM.POISSON_RATIO, 0.3), (KM.DENSITY, 1.0e-9), (SMA.CROSS_AREA, 1.0e-4), (SMA.I22, 1.0e-8), (SMA.I33, 1.0e-8), (SMA.TORSIONAL_INERTIA, 1.0e-8), (KM.CONSTITUTIVE_LAW, SMA.BeamConstitutiveLaw())): beam.SetValue(variable, value)
            model_part.CreateNewElement("CrLinearBeamElement3D2N", 2, [1, 2], beam).Initialize(model_part.ProcessInfo)
            settings = KM.Parameters("""{"Parameters" : {"model_part_name" : "rotor", "angular_velocity" : "", "discs" : [{"node_id" : 1, "mass" : 10.0, "diametral_inertia" : 0.5, "polar_inertia" : 1.0}],
                "bearings" : [{"node_id" : 1, "table" : [[0.0, 4.0e5, 0.0, 0.0, 4.0e5, 800.0, 0.0, 0.0, 800.0]]}], "unbalances" : [{"node_id" : 1, "unbalance" : 0.01, "angle" : 30.0}]}}""")
            settings["Parameters"]["angular_velocity"].SetString(speed)
            process = Factory(settings, model)
            moment = model_part.CreateNewCondition("PointMomentCondition3D1N", 100, [1], beam)
            amplitude = 0.01 * 300.0**2 / (stiffness - mass * 300.0**2 + 1.0j * damping * 300.0) * np.exp(1.0j * math.radians(30.0))
            # Forward moment that turns with the shaft:  - w^2 (I_d - I_p) + k + i c w
            tilt = 5.0 / (tilt_stiffness - 300.0**2 * (inertia - 2.0 * inertia) + 1.0j * tilt_damping * 300.0)
            errors, time_step = [], 1.0e-4
            moment.SetValue(SMA.POINT_MOMENT, KM.Array3([0.0, 5.0, 0.0]))
            for time in _solve_steps(model_part, process, 5000, time_step):
                phase = np.exp(300.0j * (time + time_step))
                moment.SetValue(SMA.POINT_MOMENT, KM.Array3([0.0, 5.0 * phase.real, 5.0 * phase.imag]))
                if time > 0.45:
                    phase, node = np.exp(300.0j * time), model_part.GetNode(1)
                    motion = node.GetSolutionStepValue(KM.DISPLACEMENT_Y) + 1.0j * node.GetSolutionStepValue(KM.DISPLACEMENT_Z)
                    rotation = node.GetSolutionStepValue(KM.ROTATION_Y) + 1.0j * node.GetSolutionStepValue(KM.ROTATION_Z)
                    errors.append((abs(motion / (amplitude * phase) - 1.0), abs(rotation / (tilt * phase) - 1.0)))
            np.testing.assert_allclose(np.max(errors, axis=0), 0.0, atol=2.0e-3)

    def test_rotating_frame(self):
        """Shaft of solid elements. In the frame that turns with it the frequencies are the ones of the fixed frame minus the speed"""
        model = KM.Model()
        model_part = model.CreateModelPart("solid")
        model_part.ProcessInfo[KM.DOMAIN_SIZE] = 3
        for variable in (KM.DISPLACEMENT, KM.REACTION, KM.VOLUME_ACCELERATION): model_part.AddNodalSolutionStepVariable(variable)
        properties = model_part.CreateNewProperties(1)
        for variable, value in ((KM.YOUNG_MODULUS, E), (KM.POISSON_RATIO, 0.0), (KM.DENSITY, RHO), (KM.CONSTITUTIVE_LAW, SMA.LinearElastic3DLaw())): properties.SetValue(variable, value)
        number, width, length, ids = 8, 0.2, 4.0, {}
        for i in range(2 * number + 1):
            for j in range(3):
                for k in range(3):
                    ids[i, j, k] = len(ids) + 1
                    model_part.CreateNewNode(ids[i, j, k], length * i / (2 * number), width * (0.5 * j - 0.5), width * (0.5 * k - 0.5))
        local = [(-1, -1, -1), (1, -1, -1), (1, 1, -1), (-1, 1, -1), (-1, -1, 1), (1, -1, 1), (1, 1, 1), (-1, 1, 1), (0, -1, -1), (1, 0, -1), (0, 1, -1), (-1, 0, -1), (-1, -1, 0), (1, -1, 0), (1, 1, 0), (-1, 1, 0), (0, -1, 1), (1, 0, 1), (0, 1, 1), (-1, 0, 1), (0, 0, -1), (0, -1, 0), (1, 0, 0), (0, 1, 0), (-1, 0, 0), (0, 0, 1), (0, 0, 0)]
        for axis in "XYZ": KM.VariableUtils().AddDof(KM.KratosGlobals.GetVariable("DISPLACEMENT_" + axis), KM.KratosGlobals.GetVariable("REACTION_" + axis), model_part)
        for i in range(number): model_part.CreateNewElement("TotalLagrangianElement3D27N", i + 1, [ids[2 * i + 1 + a, 1 + b, 1 + c] for a, b, c in local], properties).Initialize(model_part.ProcessInfo)
        for i in (0, 2 * number):
            for j in range(3):
                for k in range(3):
                    model_part.GetNode(ids[i, j, k]).Fix(KM.DISPLACEMENT_Y)
                    model_part.GetNode(ids[i, j, k]).Fix(KM.DISPLACEMENT_Z)
        model_part.GetNode(ids[0, 1, 1]).Fix(KM.DISPLACEMENT_X)
        conditions = SMA.RotatingBodyLoadUtility.CreateConditions(model_part, "rotation")
        strategy = KM.ResidualBasedNewtonRaphsonStrategy(model_part, KM.ResidualBasedIncrementalUpdateStaticScheme(), KM.DisplacementCriteria(1.0e-9, 1.0e-16), KM.ResidualBasedBlockBuilderAndSolver(KM.SkylineLUFactorizationSolver()), 10, False, False, True)
        strategy.SetEchoLevel(0)
        strategy.Initialize()
        at_rest = CalculateRotatingFrameModes(model_part, conditions, 0.0, 2, axis=(1.0, 0.0, 0.0), shift_frequency=20.0).eigenvalues.imag
        np.testing.assert_allclose(at_rest[0], at_rest[1], rtol=1.0e-6)
        speed = 500.0
        modes = CalculateRotatingFrameModes(model_part, conditions, speed, 4, axis=(1.0, 0.0, 0.0), solve_static=strategy.Solve, shift_frequency=60.0).eigenvalues
        self.assertLess(np.abs(modes.real).max(), 1.0e-6 * speed)
        # The first one is the second mode of the shaft. The gyroscopic moments separate both frequencies in the fixed frame
        half = width**2 / 12.0 * (math.pi / length)**2 * speed
        expected = sorted((abs(at_rest[0] + half - speed), at_rest[0] - half + speed))
        np.testing.assert_allclose(sorted(modes.imag)[1:3], expected, rtol=1.0e-3)
        self.assertGreater(half, 2.0e-3 * speed) # It is larger than the tolerance


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
