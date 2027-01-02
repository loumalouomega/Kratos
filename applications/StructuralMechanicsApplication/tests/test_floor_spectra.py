import math
import os
import tempfile

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.StructuralMechanicsApplication.floor_spectrum_process import FloorSpectrumProcess
from KratosMultiphysics.StructuralMechanicsApplication.seismic.accelerogram import Accelerogram
from KratosMultiphysics.StructuralMechanicsApplication.seismic.accelerogram_generator import GenerateStochastic
from KratosMultiphysics.StructuralMechanicsApplication.seismic.floor_spectra import Broaden, CalculateFloorSpectra, CreateEnvelope, CreateModalAccelerance, CreateModeAccelerance, Equipment, Smooth
from KratosMultiphysics.StructuralMechanicsApplication.seismic.response_spectrum_tools import ResponseSpectrum

MASS, STIFFNESS, DAMPING = 1.0, 4000.0, 0.07
MASSES, STIFFNESSES = np.array([0.05, 0.025, 0.025]), np.array([200.0, 800.0, 50.0])
FREQUENCIES = np.sqrt(STIFFNESSES / MASSES) / (2.0 * math.pi)
TOTAL = MASS + MASSES.sum()
FLOOR = math.sqrt(STIFFNESS / TOTAL) / (2.0 * math.pi)


def _matrices(masses, stiffnesses, dampings):
    """Chain for the floors, whose last one has the equipment. The data are (floors, equipment)"""
    size = len(masses[0]) + len(masses[1])
    last = len(masses[0]) - 1
    stiffness, damping, incidence = np.zeros((size, size)), np.zeros((size, size)), np.zeros(size)
    springs = [(i - 1, i, stiffnesses[0][i], dampings[0][i]) for i in range(last + 1)] + [(last, last + 1 + i, k, c) for i, (k, c) in enumerate(zip(stiffnesses[1], dampings[1]))]
    for i, j, k, c in springs:
        vector = np.zeros(size)
        vector[j] = 1.0
        if i >= 0: vector[i] = -1.0
        stiffness += k * np.outer(vector, vector)
        damping += c * np.outer(vector, vector)
    return np.diag(np.concatenate(masses)), damping, stiffness


def _response(mass, damping, stiffness, record, dof, size=2**15):
    """Absolute acceleration for the motion of the base, with the complete system in the frequency domain"""
    p = 2.0 * math.pi * np.fft.rfftfreq(size, record.time_step)
    unit = np.ones(len(mass))
    ratios = np.array([1.0 + w**2 * np.linalg.solve(stiffness - w**2 * mass + 1.0j * w * damping, mass @ unit)[dof] for w in p])
    return Accelerogram(record.time_step, np.fft.irfft(np.fft.rfft(record.acceleration, size) * ratios, size)[:len(record.acceleration)])


class TestFloorSpectra(KratosUnittest.TestCase):

    def test_factor(self):
        """One floor and three oscillators: a direct solution with four masses, and the value near 10 Hz"""
        equipment = Equipment(MASSES, FREQUENCIES, 0.05)
        accelerance = CreateModeAccelerance(TOTAL, FLOOR, DAMPING)
        p = 2.0 * math.pi * np.linspace(0.1, 40.0, 400)
        factor = equipment.CalculateFactor(p, accelerance(p))
        floor_damping = 2.0 * DAMPING * math.sqrt(STIFFNESS * TOTAL)
        complete = _matrices(([MASS], MASSES), ([STIFFNESS], STIFFNESSES), ([floor_damping], 0.1 * np.sqrt(STIFFNESSES * MASSES)))
        simple = _matrices(([TOTAL], []), ([STIFFNESS], []), ([floor_damping], []))
        ratios = [[1.0 + w**2 * np.linalg.solve(k - w**2 * m + 1.0j * w * c, m.sum(axis=1))[0] for w in p] for m, c, k in (complete, simple)]
        np.testing.assert_allclose(factor, np.array(ratios[0]) / np.array(ratios[1]), rtol=1.0e-10)
        ten = 2.0 * math.pi * np.array([10.0])
        self.assertAlmostEqual(abs(equipment.CalculateFactor(ten, accelerance(ten))[0]), 0.263, 2)

        np.testing.assert_allclose(Equipment(0.0, 5.0, 0.05).CalculateFactor(p, accelerance(p)), 1.0)
        np.testing.assert_allclose(Equipment(0.1, 1.0e5, 0.05).CalculateFactor(p, accelerance(p)), 1.0, atol=1.0e-5)

    def test_published_spectrum(self):
        """Values of the test sdld109 of Code_Aster: 20 Hz in the base"""
        times = np.arange(0.0, 20.0, 1.0e-3)
        floor = _response(*_matrices(([TOTAL], []), ([STIFFNESS], []), ([2.0 * DAMPING * math.sqrt(STIFFNESS * TOTAL)], [])), Accelerogram(1.0e-3, np.sin(40.0 * math.pi * times)), 0)
        corrected = Equipment(MASSES, FREQUENCIES, 0.05).Correct(floor, CreateModeAccelerance(TOTAL, FLOOR, DAMPING))
        spectrum = CalculateFloorSpectra([corrected], [0.05], np.array([5.0, 10.0, 15.0, 20.0, 25.0]))[0]
        np.testing.assert_allclose(spectrum.accelerations, [0.4259, 1.4405, 1.9375, 3.3982, 1.4601], rtol=2.0e-3)

    def test_building(self):
        """Three floors, whose modes do not see the equipment. The motion and the spectrum are the ones of the complete system"""
        masses, stiffnesses = np.array([1.0, 1.0, 0.8]), np.array([9000.0, 7000.0, 5000.0])
        equipment_mass, frequency = np.array([0.1, 0.05]), np.array([6.0, 11.0])
        mass, _, stiffness = _matrices((masses + [0.0, 0.0, 0.15], []), (stiffnesses, []), (0.0 * masses, []))
        beta = 0.0015 # Damping proportional to the stiffness
        equipment_stiffness = equipment_mass * (2.0 * math.pi * frequency)**2
        complete = _matrices((masses, equipment_mass), (stiffnesses, equipment_stiffness), (beta * stiffnesses, 0.08 * np.sqrt(equipment_mass * equipment_stiffness)))
        record = GenerateStochastic(10.0, 0.005, 6.0, 1.0, seed=3)
        expected, simple = _response(*complete, record, 2), _response(mass, beta * stiffness, stiffness, record, 2)
        root = np.sqrt(np.diag(mass))
        eigenvalues, vectors = np.linalg.eigh(stiffness / np.outer(root, root))
        w = np.sqrt(eigenvalues)
        accelerance = CreateModalAccelerance(w, 0.5 * beta * w, np.ones(3), vectors[2] / root[2])
        corrected = Equipment(equipment_mass, frequency, 0.04).Correct(simple, accelerance, 20.0)
        self.assertGreater(np.abs(simple.acceleration - expected.acceleration).max(), 0.2 * expected.peak_acceleration)
        np.testing.assert_allclose(corrected.acceleration, expected.acceleration, atol=5.0e-3 * expected.peak_acceleration)
        frequencies = np.linspace(1.0, 25.0, 60)
        spectra = [CalculateFloorSpectra([item], [0.02], frequencies)[0].accelerations for item in (simple, corrected, expected)]
        np.testing.assert_allclose(spectra[1], spectra[2], rtol=0.01)
        # Near the equipment the usual spectrum is much larger
        near = int(np.argmin(np.abs(frequencies - 6.0)))
        self.assertGreater(spectra[0][near], 1.5 * spectra[2][near])

        # Only with two modes and the static flexibility of the other one it is nearly the same
        flexibility = np.linalg.inv(stiffness)[2, 2] - np.sum((vectors[2, :2] / root[2])**2 / eigenvalues[:2])
        reduced = Equipment(equipment_mass, frequency, 0.04).Correct(simple, CreateModalAccelerance(w[:2], 0.5 * beta * w[:2], [1.0, 1.0], vectors[2, :2] / root[2], flexibility), 20.0)
        np.testing.assert_allclose(CalculateFloorSpectra([reduced], [0.02], frequencies)[0].accelerations, spectra[2], rtol=0.02)

    def test_design_spectra(self):
        """Broadening, smoothing and envelope are never below the curve"""
        records = [GenerateStochastic(10.0, 0.01, 4.0, 1.0, seed=seed) for seed in (1, 2)]
        frequencies = np.geomspace(0.5, 30.0, 90)
        envelope = CalculateFloorSpectra(records, [0.02, 0.05], frequencies)
        self.assertTrue(np.all(envelope[0].accelerations > envelope[1].accelerations))
        raw = envelope[0]
        parts = [CalculateFloorSpectra([record], [0.02], frequencies)[0] for record in records]
        np.testing.assert_allclose(CreateEnvelope(parts).accelerations, raw.accelerations)
        fine = np.geomspace(0.5, 30.0, 2000)
        wide = Broaden(raw, 0.15)
        self.assertTrue(np.all(wide(fine) >= raw(fine) * (1.0 - 1.0e-9)))
        peak = raw.frequencies[np.argmax(raw.accelerations)]
        np.testing.assert_allclose(wide(np.array([0.851, 1.0, 1.149]) * peak), raw.accelerations.max())
        for shift in (0.85, 1.15): self.assertTrue(np.all(wide(fine * shift) >= raw(fine) * (1.0 - 1.0e-9)))
        smooth = Smooth(wide, 0.1)
        self.assertLess(len(smooth.frequencies), 0.3 * len(wide.frequencies))
        ratio = smooth(fine) / wide(fine)
        self.assertGreater(ratio.min(), 1.0 - 1.0e-9)
        self.assertLess(ratio.max(), 1.1 + 1.0e-9)
        with self.assertRaisesRegex(ValueError, "same damping"): CreateEnvelope(envelope)
        with self.assertRaisesRegex(ValueError, "must have damping"): Equipment(1.0, 1.0, 0.0)

    def test_process(self):
        """The node has the relative acceleration, and the volume acceleration is the one of the ground with the opposite sign"""
        record = GenerateStochastic(8.0, 0.01, 5.0, 1.0, seed=7)
        model = KM.Model()
        model_part = model.CreateModelPart("Building")
        for variable in (KM.ACCELERATION, KM.VOLUME_ACCELERATION): model_part.AddNodalSolutionStepVariable(variable)
        node = model_part.CreateNewNode(4, 0.0, 0.0, 0.0)
        with tempfile.TemporaryDirectory() as folder:
            name = os.path.join(folder, "spectra.dat")
            settings = KM.Parameters("""{"model_part_name" : "Building", "node_id" : 4, "direction" : "Y", "gravity_acceleration" : -9.81, "frequency_range" : [1.0, 20.0], "broadening_ratio" : 0.1, "smoothing_tolerance" : 0.05,
                "equipment" : [{"mass" : 0.1, "frequency" : 8.0, "damping" : 0.03}], "floor_mode" : {"mass" : 1.1, "frequency" : 9.0}}""")
            settings.AddString("output_file_name", name)
            process = FloorSpectrumProcess(model, settings)
            for i, value in enumerate(record.acceleration):
                model_part.ProcessInfo[KM.TIME] = 0.01 * (i + 1)
                node.SetSolutionStepValue(KM.ACCELERATION_Y, 3.0 * value)
                node.SetSolutionStepValue(KM.VOLUME_ACCELERATION_Y, -9.81 - value)
                process.ExecuteFinalizeSolutionStep()
            process.ExecuteFinalize()
            table = np.loadtxt(name)
        self.assertEqual(table.shape[1], 3)
        expected = Equipment(0.1, 8.0, 0.03).Correct(record.Scale(4.0), CreateModeAccelerance(1.1, 9.0, 0.05))
        raw = CalculateFloorSpectra([expected], [0.02], np.geomspace(1.0, 20.0, 100))[0]
        # The file has other frequencies, and the peaks between two of them can be a little lower
        self.assertGreater((np.exp(np.interp(np.log(raw.frequencies), np.log(table[:, 0]), np.log(table[:, 1]))) / raw.accelerations).min(), 0.97)
        process.times[-1] += 0.005
        with self.assertRaisesRegex(Exception, "constant time step"): process.GetRecord()


if __name__ == '__main__':
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
