import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.ConstitutiveLawsApplication as CLA

from KratosMultiphysics.ConstitutiveLawsApplication.material_point_analysis import MaterialPointAnalysis


class TestRainflowFatigueLaw(KratosUnittest.TestCase):
    """Option RAINFLOW_COUNTING of the high cycle fatigue laws"""

    def _run(self, peaks, use_rainflow, steps=8):
        """Uniaxial stress between the peaks, in MPa. Returns the number of cycles, the reduction factor and the maximum stress of each new cycle."""
        history = [0.0]
        for a, b in zip([0.0] + peaks[:-1], peaks): history += [a + (b - a) * (i + 1) / steps for i in range(steps)]
        settings = KM.Parameters("""{
            "constitutive_law"    : {"name" : "SmallStrainHighCycleFatigue3DLawVonMises"},
            "material_parameters" : {"YOUNG_MODULUS" : 200000.0, "POISSON_RATIO" : 0.0, "FRACTURE_ENERGY" : 1000.0, "YIELD_STRESS" : 900.0, "SOFTENING_TYPE" : 1,
                "HIGH_CYCLE_FATIGUE_COEFFICIENTS" : [0.3, 2.0, 0.5, 0.0068, 3.2, 0.01, 0.0068]},
            "controls"            : {"XX" : {"type" : "strain", "table" : []}},
            "time_steps"          : {}
        }""")
        settings["controls"]["XX"]["table"].SetMatrix(KM.Matrix([[float(i), stress / 200000.0] for i, stress in enumerate(history)]))
        settings["time_steps"].AddDouble("end_time", len(history) - 1.0)
        settings["time_steps"].AddInt("number_of_steps", len(history) - 1)
        if use_rainflow: settings["material_parameters"].AddBool("RAINFLOW_COUNTING", True)
        analysis = MaterialPointAnalysis(settings)
        process_info = analysis.driver.GetProcessInfo()
        process_info[CLA.CURRENT_LOAD_TYPE] = True
        analysis.Run()
        law = analysis.driver.GetConstitutiveLaw()
        # The number of cycles begins at one
        return law.GetValue(KM.KratosGlobals.GetVariable("NUMBER_OF_CYCLES")) - 1, law.GetValue(CLA.FATIGUE_REDUCTION_FACTOR), history

    def test_constant_amplitude(self):
        """Both ways count the same cycles, except for the first one or the last one"""
        peaks = [500.0, -300.0] * 20
        cycles, factor, _ = self._run(peaks, False)
        rainflow_cycles, rainflow_factor, _ = self._run(peaks, True)
        self.assertLessEqual(abs(cycles - rainflow_cycles), 1)
        self.assertLess(rainflow_factor, 1.0)
        self.assertAlmostEqual(factor, rainflow_factor, 3)

    def test_variable_amplitude(self):
        """Small cycles in the large ones. The detection with three points takes the small minimum with the large maximum, and loses the large cycles."""
        peaks = [500.0, 300.0, 400.0, -400.0, 100.0, -100.0] * 10
        _, factor, history = self._run(peaks, False)
        rainflow_cycles, rainflow_factor, _ = self._run(peaks, True)
        expected = sum(count == 1.0 for _, _, count in SMA.CountRainflowCycles(history))
        # The last one can be waiting for the next step
        self.assertLessEqual(abs(rainflow_cycles - expected), 1)
        # The loss of strength is larger with the large cycles
        self.assertGreater(1.0 - rainflow_factor, 2.0 * (1.0 - factor))


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
