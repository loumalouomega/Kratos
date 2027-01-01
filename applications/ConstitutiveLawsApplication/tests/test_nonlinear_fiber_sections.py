import math

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.ConstitutiveLawsApplication as CLA
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis
from beam_test_utilities import CreateBeam, CreateBeamStrategy, SolveStep

# N and mm
young_modulus, yield_stress = 200000.0, 250.0
plastic_steel = (2, "UniaxialChabocheLaw", {"YOUNG_MODULUS" : young_modulus, "YIELD_STRESS" : yield_stress, "CHABOCHE_C" : [0.0], "CHABOCHE_GAMMA" : [0.0]})


def _variables(width, height, modulus):
    return {"YOUNG_MODULUS" : modulus, "POISSON_RATIO" : 0.2, "DENSITY" : 1.0e-9, "CROSS_AREA" : width * height, "I22" : width * height**3 / 12.0, "I33" : height * width**3 / 12.0,
            "IT" : 0.2 * width * height**3, "AREA_EFFECTIVE_Y" : 5.0 / 6.0 * width * height, "AREA_EFFECTIVE_Z" : 5.0 / 6.0 * width * height}


class _Section:
    """Response of a section with a given curvature around the second axis and axial force"""
    def __init__(self, law, sub_properties, variables):
        self.model, self.mp, _ = CreateBeam("LinearTimoshenkoBeamElement3D2N", 1000.0, variables, law, sub_properties)
        self.mp.GetElement(1).Initialize(self.mp.ProcessInfo)
        self.law = self.mp.GetElement(1).CalculateOnIntegrationPoints(KM.CONSTITUTIVE_LAW, self.mp.ProcessInfo)[0]
        self.strain = np.zeros(6)

    def _values(self):
        values = KM.ConstitutiveLawParameters()
        options = KM.Flags()
        options.Set(KM.ConstitutiveLaw.COMPUTE_STRESS, True)
        options.Set(KM.ConstitutiveLaw.COMPUTE_CONSTITUTIVE_TENSOR, True)
        values.SetOptions(options)
        # The parameters only have references
        self.vectors = (KM.Vector(self.strain), KM.Vector(6), KM.Matrix(6, 6))
        values.SetStrainVector(self.vectors[0])
        values.SetStressVector(self.vectors[1])
        values.SetConstitutiveMatrix(self.vectors[2])
        values.SetMaterialProperties(self.mp.GetProperties()[1])
        values.SetElementGeometry(self.mp.GetElement(1).GetGeometry())
        values.SetProcessInfo(self.mp.ProcessInfo)
        return values

    def Calculate(self):
        values = self._values()
        self.law.CalculateMaterialResponseCauchy(values)
        return np.array(values.GetStressVector()), np.array(values.GetConstitutiveMatrix())

    def Solve(self, curvature, axial_force=0.0):
        """Bending moment at the end of a step"""
        self.strain[2] = curvature
        for _ in range(50):
            stress, tangent = self.Calculate()
            residual = axial_force - stress[0]
            if abs(residual) < 1.0e-6 * max(1.0, abs(stress[2]) / 1000.0): break
            self.strain[0] += residual / tangent[0, 0]
        else:
            raise Exception("The axial force of the section does not converge.")
        self.law.FinalizeMaterialResponseCauchy(self._values())
        return stress[2]


def _rectangle(width, height, divisions, material):
    return {"type" : "rectangle", "y" : [-0.5 * width, 0.5 * width], "z" : [-0.5 * height, 0.5 * height], "divisions" : divisions, "properties_id" : material}


def _control_displacement(mp, last, component, history):
    """Solves with the given displacements of the last node. Returns the force there and if all the steps converge"""
    variable = KM.KratosGlobals.GetVariable("DISPLACEMENT_" + component)
    reaction = KM.KratosGlobals.GetVariable("REACTION_" + component)
    last.Fix(variable)
    strategy = CreateBeamStrategy(mp, 50, 1.0e-7)
    forces = []
    for value in history:
        mp.CloneTimeStep(mp.ProcessInfo[KM.TIME] + 1.0)
        last.SetSolutionStepValue(variable, float(value))
        strategy.InitializeSolutionStep()
        strategy.Predict()
        converged = strategy.SolveSolutionStep()
        strategy.FinalizeSolutionStep()
        if not converged: return np.array(forces), False
        forces.append(last.GetSolutionStepValue(reaction))
    return np.array(forces), True


class TestPlasticSections(KratosUnittest.TestCase):
    width, height = 100.0, 200.0
    plastic_moment = yield_stress * 100.0 * 200.0**2 / 4.0

    def _law(self, divisions=100):
        return {"name" : "FiberSectionConstitutiveLaw", "section" : {"patches" : [_rectangle(self.width, self.height, [2, divisions], 2)]}}

    def test_moment_curvature(self):
        """M = M_p (1 - (k_y / k)^2 / 3) of a rectangle with perfect plasticity, and the elastic unloading."""
        section = _Section(self._law(200), [plastic_steel], _variables(self.width, self.height, young_modulus))
        yield_curvature = 2.0 * yield_stress / (young_modulus * self.height)
        for factor in (0.5, 1.0, 1.5, 2.0, 4.0, 10.0):
            moment = section.Solve(factor * yield_curvature)
            reference = 2.0 / 3.0 * factor if factor <= 1.0 else 1.0 - 1.0 / (3.0 * factor**2)
            self.assertAlmostEqual(moment / self.plastic_moment, reference, delta=1.0e-4)
        unloaded = section.Solve((10.0 - 2.0 / 3.0 / (2.0 / 3.0)) * yield_curvature)
        self.assertAlmostEqual((moment - unloaded) / self.plastic_moment, 2.0 / 3.0, delta=1.0e-4)

    def test_axial_force(self):
        """M / M_p = 1 - (N / N_p)^2"""
        for ratio in (0.3, -0.6):
            section = _Section(self._law(200), [plastic_steel], _variables(self.width, self.height, young_modulus))
            axial_force = ratio * yield_stress * self.width * self.height
            yield_curvature = 2.0 * yield_stress / (young_modulus * self.height)
            for factor in np.linspace(0.0, 30.0, 31): moment = section.Solve(factor * yield_curvature, axial_force)
            self.assertAlmostEqual(moment / self.plastic_moment, 1.0 - ratio**2, delta=2.0e-3)

    def test_tangent(self):
        """Derivative of the forces with all the strains, with some fibres in the plastic range."""
        law = {"name" : "FiberSectionConstitutiveLaw", "section" : {"patches" : [{"type" : "circle", "center" : [10.0, 20.0], "radius" : 60.0, "divisions" : [5, 16], "properties_id" : 2}]}}
        section = _Section(law, [plastic_steel], _variables(self.width, self.height, young_modulus))
        section.strain = np.array([2.0e-4, 1.0e-5, 3.0e-5, -2.0e-5, 1.0e-4, 2.0e-4])
        _, tangent = section.Calculate()
        scale, numerical = [1.0e-7, 1.0e-9, 1.0e-9, 1.0e-9, 1.0e-7, 1.0e-7], np.zeros((6, 6))
        for i in range(6):
            stresses = []
            for sign in (1.0, -1.0):
                section.strain[i] += sign * scale[i]
                stresses.append(section.Calculate()[0])
                section.strain[i] -= sign * scale[i]
            numerical[:, i] = (stresses[0] - stresses[1]) / (2.0 * scale[i])
        np.testing.assert_allclose(tangent, numerical, atol=1.0e-6 * np.abs(tangent).max())
        self.assertGreater(abs(tangent[0, 2]), 1.0)

    def test_collapse_of_a_cantilever(self):
        """The limit load is M_p / L. The elements with displacements are above it if they are long, and the one with forces is exact."""
        length, forces = 2000.0, {}
        history = np.linspace(0.0, 150.0, 101)[1:]
        for element, number in (("ForceBasedBeamElement3D2N", 1), ("LinearTimoshenkoBeamElement3D2N", 4), ("LinearTimoshenkoBeamElement3D2N", 16)):
            _, mp, last = CreateBeam(element, length, _variables(self.width, self.height, young_modulus), self._law(50), [plastic_steel], number)
            result, converged = _control_displacement(mp, last, "Z", history)
            self.assertTrue(converged, "{} {}".format(element, number))
            forces[number] = result
        limit = self.plastic_moment / length
        elastic = 1.0 / (length**3 / (3.0 * young_modulus * self.width * self.height**3 / 12.0 * (1.0 - 1.0 / 50**2)) + length / (young_modulus / 2.4 * 5.0 / 6.0 * self.width * self.height))
        self.assertAlmostEqual(forces[1][0] / (elastic * history[0]), 1.0, 6)
        self.assertLess(forces[1][-1] / limit, 1.0 + 1.0e-6)
        self.assertGreater(forces[1][-1] / limit, 0.99)
        errors = [forces[number][-1] / limit - 1.0 for number in (4, 16)]
        self.assertGreater(errors[0], 3.0 * abs(errors[1]))
        self.assertGreater(errors[0], 0.03)


class TestReinforcedConcreteColumn(KratosUnittest.TestCase):
    size, length = 300.0, 1500.0
    concrete = (2, "UniaxialKentParkConcreteLaw", {"YIELD_STRESS_COMPRESSION" : 30.0, "YIELD_STRAIN_COMPRESSION" : 0.002, "RESIDUAL_STRESS_COMPRESSION" : 6.0, "CRUSHING_STRAIN" : 0.01, "DENSITY" : 2.4e-9})
    steel = (3, "UniaxialMenegottoPintoLaw", {"YOUNG_MODULUS" : 200000.0, "YIELD_STRESS" : 450.0, "STRAIN_HARDENING_RATIO" : 0.01, "DENSITY" : 7.8e-9})
    bar_area = math.pi * 100.0

    def _law(self, divisions=30):
        bars = [{"start" : [-110.0, z], "end" : [110.0, z], "number" : 3, "area" : self.bar_area, "properties_id" : 3, "displaced_properties_id" : 2} for z in (-110.0, 110.0)]
        return {"name" : "FiberSectionConstitutiveLaw", "section" : {"patches" : [_rectangle(self.size, self.size, [1, divisions], 2)], "bars" : bars}}

    def _create(self, element, number, **additional):
        model, mp, last = CreateBeam(element, self.length, dict(_variables(self.size, self.size, 30000.0), **additional), self._law(), [self.concrete, self.steel], number)
        last.SetSolutionStepValue(SMA.POINT_LOAD, KM.Array3([-0.15 * 30.0 * self.size**2, 0.0, 0.0]))
        return model, mp, last

    def test_axial_capacity(self):
        """N = f_c A_c + f_s A_s with the strain of the peak of the concrete."""
        section = _Section(self._law(), [self.concrete, self.steel], _variables(self.size, self.size, 30000.0))
        section.strain[0] = -0.002
        stress, _ = section.Calculate()
        section.law.FinalizeMaterialResponseCauchy(section._values())
        geometry = np.array(section.law.GetValue(SMA.FIBER_GEOMETRY))
        fibre_stress = np.array(section.law.GetValue(SMA.FIBER_STRESS))
        steel_stress = fibre_stress[np.isclose(geometry[:, 3], 3.0)]
        self.assertEqual(len(steel_stress), 6)
        e = 0.002 * 200000.0 / 450.0
        reference = -450.0 * (0.01 * e + 0.99 * e / (1.0 + e**20)**0.05)
        np.testing.assert_allclose(steel_stress, reference)
        self.assertAlmostEqual(stress[0] / (-30.0 * (self.size**2 - 6.0 * self.bar_area) + 6.0 * self.bar_area * reference), 1.0, 10)

    def test_moment_by_equilibrium(self):
        """With a large curvature the bars yield, so the moment is near the one of a rectangular block of stresses."""
        section = _Section(self._law(60), [(2, self.concrete[1], dict(self.concrete[2], CRUSHING_STRAIN=0.1)), (3, self.steel[1], dict(self.steel[2], STRAIN_HARDENING_RATIO=1.0e-4))], _variables(self.size, self.size, 30000.0))
        axial_force = -0.15 * 30.0 * self.size**2
        for curvature in np.linspace(0.0, 1.2e-4, 41): moment = section.Solve(curvature, axial_force)
        # Both layers yield, so the concrete takes the axial force
        depth = -axial_force / (30.0 * self.size)
        block = -axial_force * 0.5 * (self.size - depth) + 2.0 * 3.0 * self.bar_area * 450.0 * 110.0
        self.assertAlmostEqual(moment / block, 1.0, delta=0.05)

    def test_cyclic_column(self):
        """One element with forces is like a fine mesh of the elements with displacements."""
        amplitudes = [5.0, -5.0, 10.0, -10.0, 15.0, -15.0, 0.0]
        history = np.concatenate([np.linspace(a, b, max(3, int(abs(b - a) / 1.0)) + 1)[1:] for a, b in zip([0.0] + amplitudes[:-1], amplitudes)])
        results = []
        for element, number in (("ForceBasedBeamElement3D2N", 1), ("LinearTimoshenkoBeamElement3D2N", 8)):
            _, mp, last = self._create(element, number)
            # The axial force before the cycles
            forces, converged = _control_displacement(mp, last, "Z", np.concatenate(([0.0], history)))
            self.assertTrue(converged, element + " step {}".format(len(forces)))
            results.append(forces[1:])
        force, reference = results
        self.assertLess(np.abs(force - reference).max(), 0.1 * np.abs(reference).max())
        # It dissipates energy, and the axial force is always in equilibrium
        energy = np.sum(0.5 * (force[1:] + force[:-1]) * np.diff(history))
        self.assertGreater(energy, 0.5 * np.abs(force).max() * 15.0)

    def test_restart(self):
        """The state of the fibres and of the element is in the restart files."""
        for element, number in (("ForceBasedBeamElement3D2N", 1), ("LinearTimoshenkoBeamElement3D2N", 2)):
            model, mp, last = self._create(element, number)
            _control_displacement(mp, last, "Z", [0.0, 4.0, 8.0, 6.0])
            serializer = KM.StreamSerializer()
            serializer.Save("Model", model)
            new_model = KM.Model()
            serializer.Load("Model", new_model)
            new = new_model["Beam"]
            results = []
            for part in (mp, new):
                part.ProcessInfo[KM.IS_RESTARTED] = True # A new strategy does not initialize the elements again
                forces, converged = _control_displacement(part, part.GetNode(last.Id), "Z", [5.0, 4.0, 3.0, 2.0, 1.0, 0.0, -1.0, -2.0])
                self.assertTrue(converged)
                results.append(forces)
            force, new_force = results
            np.testing.assert_allclose(new_force, force, rtol=1.0e-8)

    def test_plastic_hinge(self):
        """With softening the response depends on the number of points with the rule of Lobatto, and not with a length of the hinge."""
        history = np.linspace(0.0, 30.0, 31)[1:]

        def run(order, hinge=None):
            additional = {"INTEGRATION_ORDER" : order}
            if hinge: additional["PLASTIC_HINGE_LENGTH"] = hinge
            concrete = self.concrete[:2] + (dict(self.concrete[2], CRUSHING_STRAIN=0.02),)
            steel = self.steel[:2] + (dict(self.steel[2], STRAIN_HARDENING_RATIO=1.0e-4),)
            model, mp, last = CreateBeam("ForceBasedBeamElement3D2N", self.length, dict(_variables(self.size, self.size, 30000.0), **additional), self._law(), [concrete, steel], 1)
            last.SetSolutionStepValue(SMA.POINT_LOAD, KM.Array3([-0.3 * 30.0 * self.size**2, 0.0, 0.0]))
            forces, converged = _control_displacement(mp, last, "Z", history)
            self.assertTrue(converged, "{} {} {}".format(order, hinge, len(forces)))
            return forces

        hinge = [run(order, 150.0) for order in (1, 2, 4)]
        lobatto = [run(order) for order in (4, 8)]
        peak = hinge[1].max()
        self.assertLess(hinge[1][-1], 0.9 * peak)
        for other in (hinge[0], hinge[2]): self.assertLess(np.abs(other - hinge[1]).max(), 0.02 * peak)
        self.assertGreater(np.abs(lobatto[0] - lobatto[1]).max(), 0.1 * peak)


class TestReinforcedConcreteFrame(KratosUnittest.TestCase):
    def test_project_files(self):
        """Portal frame with one element in each column and two in the beam: loads on the columns and a cyclic displacement of the top."""
        with KratosUnittest.WorkFolderScope("fiber_section_frame", __file__):
            with open("ProjectParameters.json") as file: parameters = KM.Parameters(file.read())
            model = KM.Model()
            displacements, shears, moments = [], [], []

            class Analysis(StructuralMechanicsAnalysis):
                def FinalizeSolutionStep(self):
                    super().FinalizeSolutionStep()
                    mp = self.model["Structure"]
                    displacements.append(mp.GetNode(2).GetSolutionStepValue(KM.DISPLACEMENT_X))
                    shears.append([mp.GetNode(i).GetSolutionStepValue(KM.REACTION_X) for i in (1, 2, 4)])
                    moments.append([mp.GetElement(i).CalculateOnIntegrationPoints(SMA.BENDING_MOMENT, mp.ProcessInfo) for i in (1, 4)])
                    vertical = [mp.GetNode(i).GetSolutionStepValue(KM.REACTION_Y) for i in (1, 4)]
                    self.vertical = sum(vertical)

            analysis = Analysis(model, parameters)
            analysis.Run()

        displacements, shears, moments = np.array(displacements), np.array(shears), np.array(moments)
        np.testing.assert_allclose(shears.sum(axis=1), 0.0, atol=1.0) # N
        self.assertAlmostEqual(analysis.vertical / 800000.0, 1.0, 8)
        # Equilibrium of each column, without loads between its ends
        for column, base_shear in ((0, shears[:, 0]), (1, shears[:, 2])):
            np.testing.assert_allclose(moments[:, column, -1] - moments[:, column, 0], -base_shear * 3000.0, atol=1.0e-5 * np.abs(moments).max())
        # Ductile cycles with hysteresis
        top = shears[:, 1]
        self.assertGreater(np.sum(0.5 * (top[1:] + top[:-1]) * np.diff(displacements)), 0.25 * top.max() * displacements.max())
        # Mechanism with hinges in the ends of the columns: V H = sum of the four moments, and M between the ones of the steel alone and with the axial force
        self.assertGreater(top.max() * 3000.0, 4.0 * 2.0 * 314.159 * 450.0 * 220.0)
        self.assertLess(top.max() * 3000.0, 4.0 * (2.0 * 314.159 * 450.0 * 1.1 * 220.0 + 0.5 * 400000.0 * 300.0))


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
