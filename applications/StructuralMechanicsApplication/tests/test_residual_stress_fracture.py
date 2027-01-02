import math

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.kratos_utilities as kratos_utilities
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication.compute_energy_release_rate_process import ComputeEnergyReleaseRateProcess
import test_crack_front
from test_crack_front import _Plate, _solve, _crack_coordinates, _crack_settings, _create_point_loads, _graded, load_node
from test_rotating_body_and_energy import _run, _settings

has_claw = kratos_utilities.CheckIfApplicationsAvailable("ConstitutiveLawsApplication")
if has_claw:
    import KratosMultiphysics.ConstitutiveLawsApplication as CLA


class TestResidualStressFracture(KratosUnittest.TestCase):
    """Right half of a plate with a centre crack, and a weld with residual stress. The strain of the weld changes only with x, so the stress before the crack is the one of a strip"""
    young, poisson, a, width, height = 2.0e5, 0.3, 1.0, 10.0, 30.0
    rings = [[0.1, 0.3], [0.2, 0.6], [0.3, 0.8], [0.4, 0.95]]

    @staticmethod
    def _shape(x):
        """Shrinkage of the weld. It changes a lot near the front"""
        return np.exp(-(x / 1.5)**2)

    def _residual_stress(self, x, amplitude):
        points = np.linspace(0.0, self.width, 20001)
        values = self._shape(points)
        mean = np.sum(0.5 * (values[1:] + values[:-1])) / 20000.0
        return amplitude * (self._shape(x) - mean)

    def _solve(self, amplitude, stress, source, law=None, times=(1.0, 2.0, 3.0), steps=2, element="SmallDisplacementElement2D4N", symmetry=False, others={}, initial=True, accumulated=False, lip_stress=None, size=0.05, compute_modes=True):
        """Times: residual stress, end of the release, end of the tension. Source: "temperature" or "strain" """
        self.time = None
        def build(model_part):
            half = _graded(self.height, size, 20, 1.25)
            ys = half if symmetry else np.concatenate((-half[:0:-1], half))
            plate = _Plate(model_part, _crack_coordinates(self.a, self.width, size, 20), ys, lambda x: x < self.a * (1.0 - 1.0e-9), element, law or SMA.LinearElasticPlaneStress2DLaw(), young=self.young, poisson=self.poisson, others=others)
            plate.set_front(self.a)
            row = 0 if symmetry else len(plate.ys) // 2
            for node in model_part.Nodes:
                if node.X == 0.0: node.Fix(KM.DISPLACEMENT_X)
                if symmetry and node.Y == 0.0 and not plate.is_lip(node.X): node.Fix(KM.DISPLACEMENT_Y)
            if not symmetry: model_part.GetNode(plate.node(len(plate.xs) - 1, row, 0)).Fix(KM.DISPLACEMENT_Y)
            if lip_stress is not None:
                plate.lip_pressure(0.0)
                for node in list(plate.lips.Nodes) + list(plate.front.Nodes): node.SetSolutionStepValue(KM.NEGATIVE_FACE_PRESSURE, lip_stress(node.X))
            for j, sign in ((len(plate.ys) - 1, 1.0), (0, -1.0)):
                if symmetry and j == 0: continue
                for i in range(len(plate.xs) - 1):
                    for p in (0, 1): load_node(model_part, plate.node(i + p, j, 1), [0.0, sign * 0.5 * stress * (plate.xs[i + 1] - plate.xs[i]), 0.0])
            _create_point_loads(model_part)
            self.loads = {node.Id: node.GetValue(SMA.POINT_LOAD)[1] for node in model_part.Nodes}
            if source == "temperature":
                for node in model_part.Nodes: node.SetSolutionStepValue(KM.TEMPERATURE, -amplitude / (self.young * 1.0e-5) * self._shape(node.X))

        def apply(model_part, time):
            if self.time is None and source == "strain":
                strain_size = (law or SMA.LinearElasticPlaneStress2DLaw()).GetStrainSize()
                columns = {}
                for element in model_part.Elements: columns.setdefault(round(element.GetGeometry().Center().X, 9), []).append(element.Id)
                for index, (x, ids) in enumerate(columns.items()):
                    column = model_part.CreateSubModelPart(f"Column{index}")
                    column.AddElements(ids)
                    strain = KM.Vector([0.0, -amplitude / self.young * self._shape(x)] + [0.0] * (strain_size - 2))
                    KM.SetInitialStateProcess2D(column, strain, KM.Vector(strain_size, 0.0), KM.Matrix(2, 2, 0.0)).ExecuteInitializeSolutionStep()
            self.time = time
            factor = min(1.0, max(0.0, time - times[1]) / (times[2] - times[1])) if initial else min(1.0, time / times[2])
            for node_id, load in self.loads.items(): model_part.GetNode(node_id).SetSolutionStepValue(SMA.POINT_LOAD_Y, factor * load)

        processes = [("compute_energy_release_rate_process", _crack_settings(self.rings, initial_state_time=times[0] if initial else -1.0, accumulated_work=accumulated, compute_modes=compute_modes, symmetry=symmetry).WriteJsonString())]
        if initial:
            interval = f"[{times[0]}, {times[1]}]"
            processes.append(("crack_release_process", '{"model_part_name" : "Structure", "crack_lips_part" : "Structure.Lips", "fixed_variable" : "%s", "interval" : %s}' % ("DISPLACEMENT_Y" if symmetry else "", interval)))
        settings = _settings(times[2], 1.0 / steps, processes=processes, temperature=source == "temperature", nonlinear=accumulated)
        analysis, model_part = _run(settings, build, apply)
        process = [process for process in analysis._GetListOfProcesses() if isinstance(process, ComputeEnergyReleaseRateProcess)][0]
        return process, model_part

    def _get_intensity_factor(self, amplitude, stress):
        """K of the residual stress in the lips, with the same mesh, plus the one of the tension"""
        process, _ = self._solve(0.0, stress, "", initial=False, lip_stress=lambda x: self._residual_stress(x, amplitude))
        results = process.history[-1][1][:, 0]
        # In a large plate K = 2 sqrt(a / pi) int_0^a s(x) / sqrt(a^2 - x^2) dx
        angles = (np.arange(2000) + 0.5) * 0.5 * math.pi / 2000
        reference = 2.0 * math.sqrt(self.a / math.pi) * np.mean(self._residual_stress(self.a * np.sin(angles), amplitude) + stress) * 0.5 * math.pi
        np.testing.assert_allclose(results[:, 2], reference, rtol=0.02)
        return results[:, 2].mean()

    def test_superposition(self):
        """In elasticity K is the one of the residual stress in the lips plus the one of the tension, for the residual stress of a strain or of a temperature, and G does not change with the ring"""
        amplitude, stress = 200.0, 50.0
        reference = self._get_intensity_factor(amplitude, stress)
        others = {KM.THERMAL_EXPANSION_COEFFICIENT: 1.0e-5, KM.REFERENCE_TEMPERATURE: 0.0}
        for source in ("strain", "temperature") if has_claw else ("strain",):
            law = CLA.ThermalLinearPlaneStress() if source == "temperature" else None
            process, _ = self._solve(amplitude, stress, source, law, others=others)
            self.assertEqual(len(process.history), 4) # There are not results before the initial state
            results = process.history[-1][1][:, 0]
            g, k, irwin = results[:, 1], results[:, 2], results[:, 6]
            np.testing.assert_allclose(k, reference, rtol=0.005)
            np.testing.assert_allclose(g, reference**2 / self.young, rtol=0.005)
            np.testing.assert_allclose(irwin, g, rtol=0.005)
            self.assertLess(np.ptp(g), 0.002 * g.mean())
            accumulated, _ = self._solve(amplitude, stress, source, law, others=others, accumulated=True)
            np.testing.assert_allclose(accumulated.history[-1][1][:, 0, 1], g, rtol=1.0e-6)

        # Without the initial state G changes with the ring
        wrong, _ = self._solve(amplitude, stress, "strain", initial=False)
        g = wrong.history[-1][1][:, 0, 1]
        self.assertGreater(np.ptp(g), 0.1 * reference**2 / self.young)

    def test_release(self):
        """The result does not change with the number of steps of the release, nor with the model of a half"""
        values = []
        for steps, symmetry in ((1, False), (5, False), (1, True)):
            process, _ = self._solve(200.0, 0.0, "strain", times=(1.0, 2.0, 2.0 + 1.0e-6), steps=steps, symmetry=symmetry)
            values.append(process.history[-1][1][:, 0, 1:3])
        np.testing.assert_allclose(values[1], values[0], rtol=1.0e-9)
        np.testing.assert_allclose(values[2], values[0], rtol=1.0e-6)

    @KratosUnittest.skipIfApplicationsNotAvailable("ConstitutiveLawsApplication")
    def test_plasticity(self):
        """J of a plate with residual stress and plastic strain around the front does not change with the ring. It tends to the one without residual stress, and it is larger"""
        others = {KM.YIELD_STRESS: 200.0, KM.ISOTROPIC_HARDENING_MODULUS: 2000.0, CLA.EXPONENTIAL_SATURATION_YIELD_STRESS: 200.0, KM.HARDENING_EXPONENT: 1.0}
        def solve(amplitude, **settings):
            return self._solve(amplitude, 130.0, "strain", KM.KratosGlobals.GetConstitutiveLaw("SmallStrainImplicitVonMisesAxisymmetric2DLaw").Clone(), element="SmallDisplacementBbarElement2D4N", others=others, steps=10, accumulated=True, compute_modes=False, **settings)[0]
        results = {amplitude: solve(amplitude).history[-1][1][:, 0, 1] for amplitude in (0.0, 1.0, 100.0)}
        # The usual J, where the crack is there from the start
        plain = solve(0.0, initial=False, times=(0.0, 0.0, 1.0)).history[-1][1][:, 0, 1]
        np.testing.assert_allclose(results[0.0], plain, rtol=1.0e-6)
        np.testing.assert_allclose(results[1.0], plain, rtol=0.02)
        self.assertLess(np.ptp(results[100.0]), 0.04 * results[100.0].mean())
        # With contained yielding the increase is near the one of the elastic superposition, (K_residual + K_tension)^2
        tension, residual = 130.0 * math.sqrt(math.pi * self.a), self._get_intensity_factor(100.0, 0.0)
        ratio = results[100.0].mean() / plain.mean()
        self.assertGreater(ratio, (1.0 + residual / tension)**2)
        self.assertLess(ratio, 1.2 * (1.0 + residual / tension)**2)


class TestInitialStatePennyCrack(KratosUnittest.TestCase):
    def test_penny_crack(self):
        """Radius 2 in a cylinder of radius 10 with 100 MPa: K is near 160.8 MPa sqrt(mm), the value of an approximate formula, and J near 0.118 N/mm, also with an initial state without stress"""
        helper = test_crack_front.TestCrack2D()
        for initial in (False, True):
            def build(model_part):
                plate = helper._build_half(model_part, 2.0, 10.0, 20.0, 0.025, SMA.LinearElasticAxisym2DLaw(), "AxisymSmallDisplacementElement2D4N", uniform=16, loads=lambda plate: helper._axisymmetric_tension(plate, 100.0), young=197000.0)
                self.loads = {node.Id: node.GetValue(SMA.POINT_LOAD)[1] for node in model_part.Nodes}
            def apply(model_part, time):
                for node_id, load in self.loads.items(): model_part.GetNode(node_id).SetSolutionStepValue(SMA.POINT_LOAD_Y, load * (1.0 if not initial or time > 1.5 else 0.0))
            process, _ = _solve(build, _crack_settings([[0.05, 0.2], [0.1, 0.4]], initial_state_time=1.0 if initial else -1.0), apply, end_time=2.0)
            np.testing.assert_allclose(process.history[-1][1][:, 0, 1], 0.118, rtol=0.01)
            np.testing.assert_allclose(process.history[-1][1][:, 0, 2], 160.8, rtol=0.01)


if __name__ == "__main__":
    KratosUnittest.main()
