import math
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest

from KratosMultiphysics.ConstitutiveLawsApplication.material_point_analysis import CreateMaterial, MaterialPointAnalysis
from KratosMultiphysics.ConstitutiveLawsApplication.law_robustness_suite import RunLawRobustnessSuite

# MPa
E, NU, SY = 200000.0, 0.3, 400.0
G, K = E / (2.0 * (1.0 + NU)), E / (3.0 * (1.0 - 2.0 * NU))
steel = {"YOUNG_MODULUS" : E, "POISSON_RATIO" : NU, "YIELD_STRESS" : SY}
GTN, ROUSSELIER, MISES = ("SmallStrainImplicit{}3DLaw".format(name) for name in ("GTN", "Rousselier", "VonMises"))
gtn = dict(steel, POROSITY=0.001, POWER_HARDENING_EXPONENT=0.1, NUCLEATION_POROSITY=0.02, NUCLEATION_STRAIN=0.1, NUCLEATION_STRAIN_DEVIATION=0.05)
rousselier = dict(steel, POROSITY=0.001, POWER_HARDENING_EXPONENT=0.1, ROUSSELIER_D=2.0, ROUSSELIER_STRESS=350.0)


def _settings(law, parameters, controls, steps, conditions=None, variables=("POROSITY", "ACCUMULATED_PLASTIC_STRAIN")):
    settings = KM.Parameters("""{"material_parameters" : {}, "controls" : {}, "linear_conditions" : {}, "time_steps" : {}}""")
    settings.AddString("constitutive_law", law)
    for name, value in parameters.items(): settings["material_parameters"].AddDouble(name, value)
    for name, (control_type, table) in controls.items():
        if not isinstance(table, list): table = [[0.0, 0.0], [1.0, table]]
        settings["controls"].AddValue(name, KM.Parameters("""{"type" : "%s", "table" : %s}""" % (control_type, table)))
    for name, factors in (conditions or {}).items():
        settings["linear_conditions"].AddValue(name, KM.Parameters("""{"stress_factors" : %s, "value" : 0.0}""" % factors))
    settings["time_steps"].AddInt("number_of_steps", steps)
    settings.AddStringArray("output_variables", list(variables))
    return settings


def _run(*args, **kwargs):
    results = MaterialPointAnalysis(_settings(*args, **kwargs)).Run()
    return {name : np.array(values) for name, values in results.items()}


def _run_triaxiality(law, parameters, triaxiality, strain, steps):
    """The lateral stresses are r times the axial one, so the mean stress is the triaxiality times the one of von Mises"""
    r = (3.0 * triaxiality - 1.0) / (3.0 * triaxiality + 2.0)
    return _run(law, parameters, {"XX" : ("strain", strain)}, steps, {"YY" : [-r, 1.0, 0.0, 0.0, 0.0, 0.0], "ZZ" : [-r, 0.0, 1.0, 0.0, 0.0, 0.0]})


def _hardening(parameters, p):
    return SY * (1.0 + E * p / SY)**parameters["POWER_HARDENING_EXPONENT"]


def _gtn_rates(parameters, triaxiality, p, f):
    """q and the rates of the strains and of the porosity with respect to p"""
    q1, f_c = 1.5, parameters.get("COALESCENCE_POROSITY", 1.0)
    d = q1 * (f if f < f_c else f_c + (1.0 / q1 - f_c) / (parameters["FAILURE_POROSITY"] - f_c) * (f - f_c))
    low, high = 0.0, 1.0
    for _ in range(60): # q / s
        x = 0.5 * (low + high)
        if x * x + 2.0 * d * math.cosh(1.5 * triaxiality * x) - 1.0 - d * d > 0.0: high = x
        else: low = x
    flow_q, flow_v = 2.0 * x, 3.0 * d * math.sinh(1.5 * triaxiality * x)
    factor = (1.0 - f) / (x * flow_q + triaxiality * x * flow_v)
    nucleation = parameters["NUCLEATION_POROSITY"] / (parameters["NUCLEATION_STRAIN_DEVIATION"] * math.sqrt(2.0 * math.pi)) * math.exp(-0.5 * ((p - parameters["NUCLEATION_STRAIN"]) / parameters["NUCLEATION_STRAIN_DEVIATION"])**2)
    return x * _hardening(parameters, p), factor * flow_q, factor * flow_v, (1.0 - f) * factor * flow_v + nucleation


def _rousselier_rates(parameters, triaxiality, p, f):
    rho = (1.0 - f) / (1.0 - parameters["POROSITY"])
    s_1, d, resistance = parameters["ROUSSELIER_STRESS"], parameters["ROUSSELIER_D"], _hardening(parameters, p)
    low, high = 0.0, rho * resistance
    for _ in range(60):
        q = 0.5 * (low + high)
        growth = d * f * math.exp(triaxiality * q / (rho * s_1))
        if q / rho + s_1 * growth > resistance: high = q
        else: low = q
    return q, 1.0, growth, (1.0 - f) * growth


def _solve_ode(rates, parameters, triaxiality, plastic_strain, steps=4000):
    """Runge-Kutta with the plastic strain of the matrix as variable. Returns the axial strain, q and f"""
    dp, state, rows = plastic_strain / steps, np.array([0.0, 0.0, parameters["POROSITY"]]), []
    for i in range(steps + 1):
        q, *k1 = rates(parameters, triaxiality, i * dp, state[2])
        rows.append((state[0] + q / (3.0 * G) + (state[1] + triaxiality * q / K) / 3.0, q, state[2]))
        k1 = np.array(k1)
        k2 = np.array(rates(parameters, triaxiality, (i + 0.5) * dp, state[2] + 0.5 * dp * k1[2])[1:])
        k3 = np.array(rates(parameters, triaxiality, (i + 0.5) * dp, state[2] + 0.5 * dp * k2[2])[1:])
        k4 = np.array(rates(parameters, triaxiality, (i + 1.0) * dp, state[2] + dp * k3[2])[1:])
        state += dp / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
    return np.array(rows).T


def _mises(stress):
    deviator = stress.copy()
    deviator[:, :3] -= stress[:, :3].mean(axis=1)[:, None]
    return np.sqrt(1.5 * ((deviator[:, :3]**2).sum(axis=1) + 2.0 * (deviator[:, 3:]**2).sum(axis=1)))


def _stretch_notched_bar(notch_radius, radius=5.0, outer_radius=9.0, half_length=20.0, size=0.5):
    """Rows with the logarithmic strain of the minimum section, the mean stress of it and the porosity of its center"""
    model = KM.Model()
    model_part = model.CreateModelPart("bar")
    model_part.ProcessInfo[KM.DOMAIN_SIZE] = 2
    for variable in (KM.DISPLACEMENT, KM.REACTION, KM.VOLUME_ACCELERATION): model_part.AddNodalSolutionStepVariable(variable)
    model_part.SetBufferSize(2)
    law = KM.Parameters("""{"law" : {"name" : "LogarithmicStrainAxisymmetric2DLaw", "base_law" : {"name" : "SmallStrainImplicitGTN3DLaw"}}}""")["law"]
    parameters = KM.Parameters("""{"INTEGRATION_ORDER" : 2}""")
    for name, value in dict(gtn, POWER_HARDENING_EXPONENT=0.15, NUCLEATION_POROSITY=0.01, COALESCENCE_POROSITY=0.03, FAILURE_POROSITY=0.15).items(): parameters.AddDouble(name, value)
    constitutive_law, properties = CreateMaterial(law, parameters)
    properties[KM.CONSTITUTIVE_LAW] = constitutive_law
    model_part.AddProperties(properties)

    # Rows of nodes, each half element
    notch_height = math.sqrt(notch_radius**2 - (notch_radius - (outer_radius - radius))**2)
    levels = list(np.linspace(0.0, notch_height, 2 * max(2, int(round(notch_height / size))) + 1))
    step = size
    while half_length - levels[-1] > 1.5 * step:
        levels += [levels[-1] + 0.5 * step, levels[-1] + step]
        step *= 1.5
    levels += [0.5 * (levels[-1] + half_length), half_length]
    columns = 2 * int(round(radius / size)) + 1
    for j, z in enumerate(levels):
        boundary = radius + notch_radius - math.sqrt(max(0.0, notch_radius**2 - z**2)) if z < notch_height else outer_radius
        for i in range(columns):
            if i % 2 == 0 or j % 2 == 0: model_part.CreateNewNode(j * columns + i + 1, boundary * i / (columns - 1), z, 0.0)
    node = lambda i, j : j * columns + i + 1
    count = 0
    for j in range(0, len(levels) - 1, 2):
        for i in range(0, columns - 1, 2):
            count += 1
            model_part.CreateNewElement("AxisymTotalLagrangianElement2D8N", count, [node(i, j), node(i + 2, j), node(i + 2, j + 2), node(i, j + 2), node(i + 1, j), node(i + 2, j + 1), node(i + 1, j + 2), node(i, j + 1)], properties)

    KM.VariableUtils().AddDof(KM.DISPLACEMENT_X, KM.REACTION_X, model_part)
    KM.VariableUtils().AddDof(KM.DISPLACEMENT_Y, KM.REACTION_Y, model_part)
    KM.VariableUtils().AddDof(KM.DISPLACEMENT_Z, KM.REACTION_Z, model_part)
    for this_node in model_part.Nodes:
        this_node.Fix(KM.DISPLACEMENT_Z)
        if this_node.X0 < 1.0e-9: this_node.Fix(KM.DISPLACEMENT_X)
        if this_node.Y0 < 1.0e-9 or this_node.Y0 > half_length - 1.0e-9: this_node.Fix(KM.DISPLACEMENT_Y)
    top = [this_node for this_node in model_part.Nodes if this_node.Y0 > half_length - 1.0e-9]
    root = model_part.GetNode(columns)
    solver = KM.SkylineLUFactorizationSolver()
    strategy = KM.ResidualBasedNewtonRaphsonStrategy(model_part, KM.ResidualBasedIncrementalUpdateStaticScheme(), KM.DisplacementCriteria(1.0e-6, 1.0e-10), KM.ResidualBasedBlockBuilderAndSolver(solver), 12, True, False, True)
    strategy.SetEchoLevel(0)
    strategy.Initialize()
    center, process_info = model_part.Elements[1], model_part.ProcessInfo
    curve, triaxiality, time, increment, velocity = [], None, 0.0, 0.002, {}

    def solve(this_time):
        """The displacement of the top is the time. The first guess has the increment of the last step, and not only the displacement of the top, which would make plastic the last row"""
        process_info[KM.TIME], process_info[KM.DELTA_TIME] = this_time, this_time - time
        for this_node in model_part.Nodes:
            guess = this_node.GetSolutionStepValue(KM.DISPLACEMENT, 1)
            guess += velocity[this_node.Id] * (this_time - time) if velocity else KM.Array3([0.0, (this_time - time) * this_node.Y0 / half_length, 0.0])
            this_node.SetSolutionStepValue(KM.DISPLACEMENT, guess)
            this_node.X, this_node.Y = this_node.X0 + guess[0], this_node.Y0 + guess[1]
        try:
            return strategy.SolveSolutionStep()
        except RuntimeError: # With a large step, the iterations can turn an element inside out
            return False

    while time < 4.0:
        model_part.CloneTimeStep(time + increment)
        strategy.InitializeSolutionStep()
        while not solve(time + increment):
            increment *= 0.5
            if increment < 1.0e-5: return curve, triaxiality
        strategy.FinalizeSolutionStep()
        velocity = {this_node.Id : (this_node.GetSolutionStepValue(KM.DISPLACEMENT) - this_node.GetSolutionStepValue(KM.DISPLACEMENT, 1)) / increment for this_node in model_part.Nodes}
        time += increment
        increment = min(1.5 * increment, 0.03)
        current_radius = radius + root.GetSolutionStepValue(KM.DISPLACEMENT_X)
        force = sum(this_node.GetSolutionStepValue(KM.REACTION_Y) for this_node in top)
        porosity = center.CalculateOnIntegrationPoints(KM.POROSITY, process_info)[0]
        curve.append((2.0 * math.log(radius / current_radius), force / (math.pi * current_radius**2), porosity))
        if triaxiality is None and curve[-1][0] > 0.02:
            stress = np.array(center.CalculateOnIntegrationPoints(KM.CAUCHY_STRESS_VECTOR, process_info)[0])[None, :6]
            triaxiality = stress[0, :3].mean() / _mises(stress)[0]
        if curve[-1][1] < 0.5 * max(row[1] for row in curve): break
    return curve, triaxiality


class TestDuctileDamageLaws(KratosUnittest.TestCase):

    def test_hydrostatic_limit(self):
        controls = {name : ("strain", 0.01) for name in ("XX", "YY", "ZZ")}
        for sign in (1.0, -1.0):
            results = _run(GTN, dict(steel, POROSITY=0.01), {name : ("strain", sign * 0.01) for name in controls}, 2000)
            mean = results["CAUCHY_STRESS_VECTOR"][:, 0]
            if sign > 0.0:
                self.assertAlmostEqual(mean.max() / SY, 2.0 / 3.0 * math.acosh((1.0 + 0.015**2) / 0.03), 3)
                self.assertAlmostEqual(mean.max() / SY, 2.7998, 3)
                self.assertGreater(results["POROSITY"][-1], 0.02)
            else: # The porosity does not decrease below the initial one
                self.assertAlmostEqual(-mean.min() / SY, 2.7998, 4)
                self.assertAlmostEqual(results["POROSITY"][-1], 0.01)
            np.testing.assert_allclose(_mises(results["CAUCHY_STRESS_VECTOR"]), 0.0, atol=1.0e-4)
        # Rousselier, with the porosity of the first plastic step
        results = _run(ROUSSELIER, dict(steel, POROSITY=0.01, ROUSSELIER_D=2.0, ROUSSELIER_STRESS=300.0), controls, 2000)
        self.assertAlmostEqual(results["CAUCHY_STRESS_VECTOR"][:, 0].max() / (300.0 * math.log(SY / (2.0 * 0.01 * 300.0))), 1.0, 2)

    def test_without_porosity(self):
        """It is the plasticity of von Mises"""
        hardening = dict(steel, ISOTROPIC_HARDENING_MODULUS=1000.0, EXPONENTIAL_SATURATION_YIELD_STRESS=500.0, HARDENING_EXPONENT=20.0)
        controls = {"XX" : ("strain", [[0.0, 0.0], [0.5, 0.03], [1.0, -0.01]]), "YY" : ("stress", 100.0), "XY" : ("strain", [[0.0, 0.0], [0.7, 0.02], [1.0, 0.01]])}
        reference = _run(MISES, hardening, controls, 40, variables=["ACCUMULATED_PLASTIC_STRAIN"])
        for law, parameters in ((GTN, {}), (ROUSSELIER, {"ROUSSELIER_D" : 2.0, "ROUSSELIER_STRESS" : 300.0})):
            results = _run(law, dict(hardening, POROSITY=0.0, **parameters), controls, 40)
            np.testing.assert_allclose(results["CAUCHY_STRESS_VECTOR"], reference["CAUCHY_STRESS_VECTOR"], atol=1.0e-4)
            np.testing.assert_allclose(results["ACCUMULATED_PLASTIC_STRAIN"], reference["ACCUMULATED_PLASTIC_STRAIN"], atol=1.0e-9)

    def test_constant_triaxiality(self):
        """Growth and nucleation, against the differential equations"""
        for law, parameters, rates in ((GTN, gtn, _gtn_rates), (ROUSSELIER, rousselier, _rousselier_rates)):
            for triaxiality, strain in ((1.0 / 3.0, 0.3), (1.5, 0.15), (3.0, 0.02)):
                x, q, f = _solve_ode(rates, parameters, triaxiality, 1.5 * strain)
                results = _run_triaxiality(law, parameters, triaxiality, strain, 400)
                points = results["STRAIN"][:, 0]
                stress = _mises(results["CAUCHY_STRESS_VECTOR"])
                self.assertGreater(x[-1], strain)
                mask = points > 1.1 * x[0]
                np.testing.assert_allclose(stress[mask], np.interp(points[mask], x, q), rtol=3.0e-3)
                np.testing.assert_allclose(results["POROSITY"][mask], np.interp(points[mask], x, f), rtol=2.0e-2)

    def test_coalescence(self):
        """The stress decreases smoothly until the failure, and the extrapolation of the porosity improves the order"""
        parameters = dict(gtn, COALESCENCE_POROSITY=0.03, FAILURE_POROSITY=0.2)
        x, q, f = _solve_ode(_gtn_rates, parameters, 1.5, 0.4, 20000)
        strain = float(np.interp(0.1, f, x))
        errors = {}
        for theta in (0.0, 0.5):
            errors[theta] = []
            for steps in (100, 200, 400):
                results = _run_triaxiality(GTN, dict(parameters, POROSITY_EXTRAPOLATION=theta), 1.5, strain, steps)
                errors[theta].append(abs(results["POROSITY"][-1] - 0.1))
        rates = {theta : math.log2(values[-2] / values[-1]) for theta, values in errors.items()}
        self.assertAlmostEqual(rates[0.0], 1.0, delta=0.25)
        self.assertGreater(rates[0.5], 1.7)
        self.assertLess(errors[0.5][-1], 0.1 * errors[0.0][-1])

        results = _run_triaxiality(GTN, parameters, 1.5, 0.4, 400)
        stress = _mises(results["CAUCHY_STRESS_VECTOR"])
        # The broken material keeps 1 % of the strength, with its hardening
        peak, failure = stress.argmax(), np.searchsorted(results["POROSITY"], 0.198)
        self.assertGreater(failure, peak)
        self.assertTrue(np.all(np.diff(stress[peak:failure]) < 0.0))
        self.assertLess(stress[-1], 0.02 * stress.max())
        self.assertGreater(stress[-1], 0.0)

    def test_rousselier_failure(self):
        parameters = dict(rousselier, COALESCENCE_POROSITY=0.05, POROSITY_ACCELERATION=3.0, FAILURE_POROSITY=0.25)
        results = _run_triaxiality(ROUSSELIER, parameters, 2.0, 0.5, 1000)
        stress = _mises(results["CAUCHY_STRESS_VECTOR"])
        self.assertTrue(np.all(np.diff(stress[stress.argmax():]) < 1.0e-6))
        self.assertLess(stress[-1], 0.02 * stress.max())

    def test_robustness(self):
        controls = {"XX" : ("strain", [[0.0, 0.0], [0.5, 0.06], [0.7, 0.04], [1.0, 0.09]]), "YY" : ("strain", [[0.0, 0.0], [1.0, -0.02]]), "XY" : ("strain", [[0.0, 0.0], [0.4, 0.05], [1.0, -0.01]])}
        optional = ["POROSITY_EXTRAPOLATION", "TVERGAARD_Q1", "TVERGAARD_Q2", "POWER_HARDENING_EXPONENT", "COALESCENCE_POROSITY", "FAILURE_POROSITY", "NUCLEATION_POROSITY", "POROSITY_ACCELERATION"]
        cases = (("GTN", dict(gtn, COALESCENCE_POROSITY=0.03, FAILURE_POROSITY=0.2)), ("Rousselier", dict(rousselier, COALESCENCE_POROSITY=0.02, POROSITY_ACCELERATION=2.0, FAILURE_POROSITY=0.1)))
        for name, parameters in cases:
            for state in ("3D", "Axisymmetric2D", "PlaneStrain2D"):
                these = dict(controls) if state != "3D" else dict(controls, ZZ=("strain", 0.01), YZ=("strain", 0.02), XZ=("strain", -0.01))
                if state == "Axisymmetric2D": these["ZZ"] = ("strain", 0.01)
                settings = KM.Parameters("""{"tolerances" : {"step_size_order" : 0.7}}""")
                settings.AddStringArray("optional_parameters", optional)
                settings.AddValue("analysis", _settings("SmallStrainImplicit{}{}Law".format(name, state), parameters, these, 60))
                for result in RunLawRobustnessSuite(settings).values():
                    with self.subTest(law=name, state=state, check=result.name):
                        self.assertTrue(result.passed, msg=str(result))

    def test_notched_bars(self):
        """Half of round bars with a minimum diameter of 10 mm, and axisymmetric elements of 8 nodes with reduced integration. A sharper notch has a larger triaxiality, and it fails before with a larger stress"""
        strains, stresses, triaxialities = [], [], []
        for notch_radius in (10.0, 6.0, 4.0):
            curve, center_triaxiality = _stretch_notched_bar(notch_radius)
            strain, stress, porosity = np.array(curve).T
            peak = stress.argmax()
            self.assertLess(stress[-1], 0.75 * stress[peak]) # The crack has started
            self.assertGreater(porosity[-1], 0.1)
            strains.append(np.interp(0.9 * stress[peak], stress[peak:][::-1], strain[peak:][::-1]))
            stresses.append(stress[peak])
            triaxialities.append(center_triaxiality)
        self.assertTrue(strains[0] > 1.15 * strains[1] > 1.15 * 1.15 * strains[2], msg=str(strains))
        self.assertTrue(stresses[0] < stresses[1] < stresses[2], msg=str(stresses))
        # Bridgman, for the beginning of the plasticity
        for notch_radius, triaxiality in zip((10.0, 6.0, 4.0), triaxialities):
            self.assertAlmostEqual(triaxiality / (1.0 / 3.0 + math.log(1.0 + 5.0 / (2.0 * notch_radius))), 1.0, delta=0.35)


if __name__ == "__main__":
    KratosUnittest.main()
