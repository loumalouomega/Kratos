import json
import math
import re

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.GeoMechanicsApplication as Geo
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.GeoMechanicsApplication.geomechanics_analysis import GeoMechanicsAnalysis
from KratosMultiphysics.GeoMechanicsApplication.geomechanics_U_Pw_T_solver import CalculateWaterViscosity, CreateWaterViscosityTable, UPwTSolver
from KratosMultiphysics.kratos_utilities import CheckIfApplicationsAvailable, DeleteFileIfExisting

# International system. The heat capacities are by unit of mass
GROUND = {"YOUNG_MODULUS" : 50.0e6, "POISSON_RATIO" : 0.25, "POROSITY" : 0.3, "DENSITY_SOLID" : 2700.0, "DENSITY_WATER" : 1000.0, "BULK_MODULUS_SOLID" : 2.0e10, "BULK_MODULUS_FLUID" : 2.0e9,
    "DYNAMIC_VISCOSITY" : 1.0e-3, "BIOT_COEFFICIENT" : 1.0, "PERMEABILITY_XX" : 1.0e-16, "PERMEABILITY_YY" : 1.0e-16, "PERMEABILITY_ZZ" : 1.0e-16, "PERMEABILITY_XY" : 0.0, "PERMEABILITY_YZ" : 0.0, "PERMEABILITY_ZX" : 0.0,
    "SPECIFIC_HEAT_CAPACITY_SOLID" : 800.0, "SPECIFIC_HEAT_CAPACITY_WATER" : 4200.0, "THERMAL_CONDUCTIVITY_WATER" : 0.6, "THERMAL_CONDUCTIVITY_SOLID_XX" : 3.0, "THERMAL_CONDUCTIVITY_SOLID_YY" : 3.0,
    "THERMAL_CONDUCTIVITY_SOLID_ZZ" : 3.0, "THERMAL_CONDUCTIVITY_SOLID_XY" : 0.0, "THERMAL_CONDUCTIVITY_SOLID_YZ" : 0.0, "THERMAL_CONDUCTIVITY_SOLID_XZ" : 0.0,
    "THERMAL_EXPANSION_COEFFICIENT_SOLID" : 1.0e-5, "THERMAL_EXPANSION_COEFFICIENT_WATER" : 1.0e-4, "SATURATED_SATURATION" : 1.0}
VAN_GENUCHTEN = {"RETENTION_LAW" : "VanGenuchtenLaw", "SATURATED_SATURATION" : 1.0, "RESIDUAL_SATURATION" : 0.05, "VAN_GENUCHTEN_AIR_ENTRY_PRESSURE" : 1.0e6, "VAN_GENUCHTEN_GN" : 1.5, "VAN_GENUCHTEN_GL" : 0.5,
    "MINIMUM_RELATIVE_PERMEABILITY" : 1.0e-4}
INCOMPRESSIBLE = {"BULK_MODULUS_SOLID" : 1.0e18, "BULK_MODULUS_FLUID" : 1.0e18}


class _Solver(UPwTSolver):
    """With a model part that is already built"""
    def import_constitutive_laws(self):
        return True


class _Problem:
    """Grid of quadrilaterals or hexahedra, and its solver"""

    def __init__(self, divisions, mapping=lambda *x: x, element="UPwSmallStrainElement", solver=None, solver_class=_Solver, **values):
        self.model = KM.Model()
        self.model_part = self.model.CreateModelPart("soil", 2)
        dimension = len(divisions)
        self.model_part.ProcessInfo[KM.DOMAIN_SIZE] = dimension
        settings = KM.Parameters('{"solver_type" : "U_Pw_T", "model_part_name" : "soil", "problem_domain_sub_model_part_list" : ["domain"], "processes_sub_model_part_list" : ["loads"], "body_domain_sub_model_part_list" : ["domain"], "max_iterations" : 30}')
        settings.AddInt("domain_size", dimension)
        for name in ("displacement", "water_pressure") + (("temperature",) if solver_class is _Solver else ()): settings.AddDouble(name + "_relative_tolerance", 1.0e-9)
        settings.AddMissingParameters(KM.Parameters(json.dumps(solver or {})))
        self.solver = solver_class(self.model, settings)
        self.solver.AddVariables()

        quadratic = "DiffOrder" in element
        factor = 2 if quadratic else 1
        self.nodes = {}
        for index in np.ndindex(*(factor * n + 1 for n in divisions)):
            if sum(i % factor for i in index) > 1: continue
            x = mapping(*(i / (factor * n) for i, n in zip(index, divisions)))
            self.nodes[index] = self.model_part.CreateNewNode(len(self.nodes) + 1, *x, *([0.0] * (3 - dimension)))
        self.properties = self.model_part.CreateNewProperties(1)
        for name, value in {**GROUND, "RETENTION_LAW" : "SaturatedLaw", "GEO_DRAINAGE_TYPE" : "FULLY_COUPLED", **values}.items():
            if value is not None: self.properties[KM.KratosGlobals.GetVariable(name)] = value
        law = "GeoLinearElasticPlaneStrain2DLaw" if dimension == 2 else "GeoIncrementalLinearElastic3DLaw"
        self.properties[KM.CONSTITUTIVE_LAW] = KM.KratosGlobals.GetConstitutiveLaw(law).Clone()
        corners = [(0, 0), (2, 0), (2, 2), (0, 2)]
        order = corners + ([(1, 0), (2, 1), (1, 2), (0, 1)] if quadratic else [])
        if dimension == 3:
            order = [(*c, z) for z in (0, 2) for c in corners]
            if quadratic: order += [(*c, 0) for c in ((1, 0), (2, 1), (1, 2), (0, 1))] + [(*c, 1) for c in corners] + [(*c, 2) for c in ((1, 0), (2, 1), (1, 2), (0, 1))]
        domain, self.loads = self.model_part.CreateSubModelPart("domain"), self.model_part.CreateSubModelPart("loads")
        for cell in np.ndindex(*divisions):
            ids = [self.nodes[tuple(factor * c + o * factor // 2 for c, o in zip(cell, offset))].Id for offset in order]
            self.model_part.CreateNewElement("%s%dD%dN" % (element, dimension, len(order)), self.model_part.NumberOfElements() + 1, ids, self.properties)
        domain.AddNodes([node.Id for node in self.model_part.Nodes])
        domain.AddElements([element.Id for element in self.model_part.Elements])
        self.time = 0.0
        self.strategy = None

    def AddCondition(self, name, nodes):
        condition = self.model_part.CreateNewCondition(name, self.model_part.NumberOfConditions() + 1, [node.Id for node in nodes], self.properties)
        self.loads.AddNodes([node.Id for node in nodes])
        self.loads.AddCondition(condition, 0)

    def Fix(self, variable, condition=lambda *i: True, value=None):
        for index, node in self.nodes.items():
            if not condition(*index): continue
            node.Fix(variable)
            if value is not None: node.SetSolutionStepValue(variable, value)

    def FixDisplacements(self, condition=lambda *i: True):
        for variable in (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.DISPLACEMENT_Z): self.Fix(variable, condition)

    def Initialize(self):
        self.solver.PrepareModelPart()
        self.solver.AddDofs()
        self.solver.Initialize()

    def Step(self, dt, update=lambda: None):
        self.time += dt
        self.model_part.ProcessInfo[KM.STEP] += 1
        self.model_part.CloneTimeStep(self.time)
        update()
        self.solver.InitializeSolutionStep()
        self.solver.Predict()
        converged = self.solver.SolveSolutionStep()
        self.solver.FinalizeSolutionStep()
        if not converged: raise RuntimeError("The step has not converged")

    def Get(self, variable, *index):
        return self.nodes[index].GetSolutionStepValue(variable)

    def GetAll(self, variable):
        return np.array([node.GetSolutionStepValue(variable) for node in self.model_part.Nodes])


def _solve_heated_column(coupling_type, element="UPwSmallStrainElement", number_of_steps=6, scheme=None, **values):
    """Column of 1 m, heated in the base and drained in the top, with a load of water pressure in the base"""
    factor = 2 if "DiffOrder" in element else 1
    problem = _Problem((1, 10), lambda x, y: (0.1 * x, y), element, {"coupling_type" : coupling_type, "water_viscosity" : True, "coupling_tolerance" : 1.0e-10, **(scheme or {})},
        PERMEABILITY_XX=1.0e-15, PERMEABILITY_YY=1.0e-15, **values)
    top = 10 * factor
    for node in problem.model_part.Nodes: node.SetSolutionStepValue(KM.TEMPERATURE, 20.0)
    problem.Initialize()
    problem.Fix(KM.DISPLACEMENT_X)
    problem.Fix(KM.DISPLACEMENT_Y, lambda i, j: j == 0)
    problem.Fix(KM.WATER_PRESSURE, lambda i, j: j == top)
    problem.Fix(KM.TEMPERATURE, lambda i, j: j in (0, top))
    update = lambda: problem.Fix(KM.TEMPERATURE, lambda i, j: j == 0, 80.0)
    for _ in range(number_of_steps): problem.Step(6.0e4 / number_of_steps, update)
    return problem


@KratosUnittest.skipUnless(CheckIfApplicationsAvailable("LinearSolversApplication"), "Missing LinearSolversApplication")
class TestThermoHydroMechanics(KratosUnittest.TestCase):

    def test_undrained_heating(self):
        """dp = 3 n (a_w - a_s) dT / (1 / M + b^2 / K) without changes of the mean total stress"""
        for element in ("UPwSmallStrainElement", "SmallStrainUPwDiffOrderElement"):
            for coupling_type in ("monolithic", "staggered"):
                for biot in (1.0, 0.7):
                    problem = _Problem((1, 1, 1), element=element, solver={"coupling_type" : coupling_type}, BIOT_COEFFICIENT=biot, PERMEABILITY_XX=1.0e-30, PERMEABILITY_YY=1.0e-30, PERMEABILITY_ZZ=1.0e-30)
                    for node in problem.model_part.Nodes: node.SetSolutionStepValue(KM.TEMPERATURE, 15.0)
                    problem.Initialize()
                    for d, variable in enumerate((KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.DISPLACEMENT_Z)): problem.Fix(variable, lambda *i, d=d: i[d] == 0)
                    problem.Fix(KM.TEMPERATURE)
                    for temperature in (25.0, 45.0): problem.Step(1.0, lambda: problem.Fix(KM.TEMPERATURE, value=temperature))
                    n, bulk_modulus = 0.3, 50.0e6 / (3.0 * (1.0 - 2.0 * 0.25))
                    pressure = 3.0 * n * (1.0e-4 - 1.0e-5) * 30.0 / ((biot - n) / 2.0e10 + n / 2.0e9 + biot**2 / bulk_modulus)
                    self.assertVectorAlmostEqual(-problem.GetAll(KM.WATER_PRESSURE) / pressure, [1.0] * problem.model_part.NumberOfNodes(), 6)
                    strain = 1.0e-5 * 30.0 + biot * pressure / (3.0 * bulk_modulus)
                    self.assertAlmostEqual(problem.Get(KM.DISPLACEMENT_X, *([2 if "Diff" in element else 1] * 3)) / strain, 1.0, 6)
                    # Effective stresses
                    stress = problem.model_part.GetElement(1).CalculateOnIntegrationPoints(KM.CAUCHY_STRESS_VECTOR, problem.model_part.ProcessInfo)[0]
                    self.assertVectorAlmostEqual(np.array(stress) / (biot * pressure), [1.0] * 3 + [0.0] * 3, 6)

    def test_drained_heating(self):
        """Free thermal strains, and stresses if the lateral ones are zero"""
        problem = _Problem((2, 2), solver={"coupling_type" : "staggered"}, BIOT_COEFFICIENT=1.0)
        problem.Initialize()
        problem.Fix(KM.WATER_PRESSURE)
        problem.Fix(KM.DISPLACEMENT_X)
        problem.Fix(KM.DISPLACEMENT_Y, lambda i, j: j == 0)
        problem.Fix(KM.TEMPERATURE)
        problem.Step(1.0, lambda: problem.Fix(KM.TEMPERATURE, value=10.0))
        self.assertAlmostEqual(problem.Get(KM.DISPLACEMENT_Y, 1, 2), 1.0e-4 * (1.0 + 0.25) / (1.0 - 0.25), 12)
        stress = problem.model_part.GetElement(1).CalculateOnIntegrationPoints(KM.CAUCHY_STRESS_VECTOR, problem.model_part.ProcessInfo)[0]
        lateral = -50.0e6 * 1.0e-4 / (1.0 - 0.25)
        self.assertVectorAlmostEqual(stress, [lateral, 0.0, lateral, 0.0], 5)

        # A new stage starts without displacements: its thermal strains are the ones of the change of temperature from its beginning
        KM.VariableUtils().SetHistoricalVariableToZero(KM.DISPLACEMENT, problem.model_part.Nodes)
        problem.solver.Initialize()
        problem.Step(1.0, lambda: problem.Fix(KM.TEMPERATURE, value=30.0))
        self.assertAlmostEqual(problem.Get(KM.DISPLACEMENT_Y, 1, 2), 2.0e-4 * (1.0 + 0.25) / (1.0 - 0.25), 12)

    def test_coupling_matrix(self):
        """Derivatives of the residual with respect to the temperature"""
        for element in ("UPwSmallStrainElement", "SmallStrainUPwDiffOrderElement"):
            problem = _Problem((1, 1), lambda x, y: (x + 0.1 * x * y, y + 0.2 * x), element, BIOT_COEFFICIENT=0.8)
            problem.Initialize()
            problem.FixDisplacements()
            problem.Fix(KM.WATER_PRESSURE)
            problem.Fix(KM.TEMPERATURE)
            problem.Step(0.5)
            solid, coupled = (problem.solver.solving_strategy.GetModelPart().GetElement(i) for i in (1, 2))
            matrix, vector = KM.Matrix(), KM.Vector()
            coupled.CalculateLocalSystem(matrix, vector, problem.model_part.ProcessInfo)
            offset = matrix.Size1() - 4
            solid.CalculateRightHandSide(vector, problem.model_part.ProcessInfo)
            reference = np.array(vector)
            self.assertEqual(len(reference), offset)
            for j, node in enumerate(list(solid.GetNodes())[:4]):
                node.SetSolutionStepValue(KM.TEMPERATURE, 1.0)
                node.SetSolutionStepValue(Geo.DT_TEMPERATURE, 2.0)
                solid.CalculateRightHandSide(vector, problem.model_part.ProcessInfo)
                difference, column = np.array(vector) - reference, np.array([matrix[i, offset + j] for i in range(offset)])
                for rows in (slice(0, offset - 4), slice(offset - 4, offset)):
                    self.assertGreater(np.linalg.norm(difference[rows]), 0.0)
                    self.assertLess(np.linalg.norm(difference[rows] + column[rows]), 1.0e-10 * np.linalg.norm(column[rows]))
                node.SetSolutionStepValue(KM.TEMPERATURE, 0.0)
                node.SetSolutionStepValue(Geo.DT_TEMPERATURE, 0.0)

    def test_monolithic_and_staggered(self):
        for element in ("UPwSmallStrainElement", "SmallStrainUPwDiffOrderElement"):
            for scheme in ({}, {"scheme_type" : "Newmark"}):
                values = {"CONSIDER_HEAT_ADVECTION" : True}
                problems = [_solve_heated_column(coupling_type, element, 6, scheme, **values) for coupling_type in ("monolithic", "staggered")]
                for variable in (KM.TEMPERATURE, KM.WATER_PRESSURE, KM.DISPLACEMENT_Y):
                    monolithic, staggered = (problem.GetAll(variable) for problem in problems)
                    self.assertGreater(np.abs(monolithic).max(), 1.0e-6)
                    self.assertLess(np.abs(monolithic - staggered).max(), 1.0e-6 * np.abs(monolithic).max())
                self.assertGreater(problems[1].solver.coupling_iterations, 1)

    def test_time_order(self):
        """Of each time integration scheme, in the staggered solution. The heating of the base is smooth"""
        for scheme, order in (({}, 1.0), ({"scheme_type" : "Newmark"}, 2.0)):
            solutions = []
            for number_of_steps in (8, 16, 32):
                problem = _Problem((1, 6), lambda x, y: (0.1 * x, y), solver={"coupling_type" : "staggered", "coupling_tolerance" : 1.0e-11, **scheme}, PERMEABILITY_XX=1.0e-15, PERMEABILITY_YY=1.0e-15)
                problem.Initialize()
                problem.Fix(KM.DISPLACEMENT_X)
                problem.Fix(KM.DISPLACEMENT_Y, lambda i, j: j == 0)
                problem.Fix(KM.WATER_PRESSURE, lambda i, j: j == 6)
                problem.Fix(KM.TEMPERATURE, lambda i, j: j in (0, 6))
                duration = 2.0e5
                for _ in range(number_of_steps): problem.Step(duration / number_of_steps, lambda: problem.Fix(KM.TEMPERATURE, lambda i, j: j == 0, 50.0 * (problem.time / duration)**3))
                solutions.append([problem.Get(KM.TEMPERATURE, 0, 2), problem.Get(KM.WATER_PRESSURE, 0, 2)])
            errors = np.abs(np.diff(solutions, axis=0))
            for measured in np.log2(errors[0] / errors[1]): self.assertAlmostEqual(measured, order, delta=0.2)

    def test_consolidation(self):
        """Terzaghi: half of the settlement with Tv = 0.197, and 90 % with 0.848. The temperature does not change"""
        permeability, n = 1.0e-15, 40
        problem = _Problem((1, n), lambda x, y: (0.05 * x, y), "SmallStrainUPwDiffOrderElement", PERMEABILITY_XX=permeability, PERMEABILITY_YY=permeability, **INCOMPRESSIBLE)
        # The load is a pressure on the skeleton, as a stress of all the ground
        modulus = 50.0e6 * 0.75 / (1.25 * 0.5)
        consolidation = permeability * modulus / 1.0e-3
        problem.AddCondition("LineLoadDiffOrderCondition2D3N", [problem.nodes[i, 2 * n] for i in (2, 0, 1)])
        load = -1.0e5
        for node in problem.loads.Nodes: node.SetSolutionStepValue(KM.KratosGlobals.GetVariable("LINE_LOAD_Y"), load)
        problem.Initialize()
        problem.Fix(KM.DISPLACEMENT_X)
        problem.Fix(KM.DISPLACEMENT_Y, lambda i, j: j == 0)
        problem.Fix(KM.WATER_PRESSURE, lambda i, j: j == 2 * n)
        settlements = {}
        factors = np.concatenate((np.geomspace(1.0e-5, 0.01, 30), np.linspace(0.01, 0.197, 41)[1:], np.linspace(0.197, 0.848, 41)[1:]))
        for previous, factor in zip(np.concatenate(([0.0], factors)), factors):
            problem.Step((factor - previous) / consolidation)
            settlements[round(factor, 6)] = problem.Get(KM.DISPLACEMENT_Y, 0, 2 * n) / (load / modulus)
        self.assertAlmostEqual(settlements[0.197], 0.5, delta=0.005)
        self.assertAlmostEqual(settlements[0.848], 0.9, delta=0.005)
        self.assertVectorAlmostEqual(problem.GetAll(KM.TEMPERATURE), [0.0] * problem.model_part.NumberOfNodes(), 9)

    def _create_flow(self, divisions, peclet, **values):
        """Strip of 1 m with a uniform flow along the axis X. Returns the problem and the heat that the water carries by unit of temperature"""
        conductivity = 0.3 * 0.6 + 0.7 * 3.0
        velocity = peclet * conductivity / (1000.0 * 4200.0)
        problem = _Problem((divisions, 1), lambda x, y: (x, 0.1 * y), CONSIDER_HEAT_ADVECTION=True, THERMAL_EXPANSION_COEFFICIENT_SOLID=None, THERMAL_EXPANSION_COEFFICIENT_WATER=None,
            PERMEABILITY_XX=1.0e-12, PERMEABILITY_YY=1.0e-12, **values)
        problem.Initialize()
        problem.FixDisplacements()
        drop = velocity * 1.0e-3 / 1.0e-12
        for (i, j), node in problem.nodes.items():
            node.Fix(KM.WATER_PRESSURE)
            for step in range(2): node.SetSolutionStepValue(KM.WATER_PRESSURE, step, drop * i / divisions)
        return problem, velocity

    def test_stationary_advection(self):
        """The stabilised solution is the one of the differential equation in the nodes"""
        divisions = 10
        for peclet in (1.0, 30.0, 1000.0):
            problem, _ = self._create_flow(divisions, peclet)
            problem.Fix(KM.TEMPERATURE, lambda i, j: i == 0, 0.0)
            problem.Fix(KM.TEMPERATURE, lambda i, j: i == divisions, 1.0)
            problem.Step(1.0e15)
            for i in range(divisions + 1):
                x = i / divisions
                self.assertAlmostEqual(problem.Get(KM.TEMPERATURE, i, 0), (math.exp(peclet * (x - 1.0)) - math.exp(-peclet)) / (1.0 - math.exp(-peclet)), 6)

    def test_heat_front(self):
        """A front that the water moves, much faster than the conduction"""
        divisions, peclet = 100, 2000.0
        problem, velocity = self._create_flow(divisions, peclet)
        problem.Fix(KM.TEMPERATURE, lambda i, j: i == 0)
        front_velocity = velocity * 1000.0 * 4200.0 / (0.3 * 1000.0 * 4200.0 + 0.7 * 2700.0 * 800.0)
        duration, number_of_steps = 0.5 / front_velocity, 100
        for _ in range(number_of_steps): problem.Step(duration / number_of_steps, lambda: problem.Fix(KM.TEMPERATURE, lambda i, j: i == 0, 1.0))
        temperatures = np.array([problem.Get(KM.TEMPERATURE, i, 0) for i in range(divisions + 1)])
        self.assertGreater(temperatures.min(), -0.03)
        self.assertLess(temperatures.max(), 1.03)
        # The energy that has entered: the position of the front
        self.assertAlmostEqual(np.sum(0.5 * (temperatures[1:] + temperatures[:-1])) / divisions, 0.5, delta=0.01)
        self.assertGreater(temperatures[35], 0.9)
        self.assertLess(temperatures[65], 0.1)

    def test_viscosity(self):
        """The flow of the same pressures is the double with 55 than with 20 degrees"""
        self.assertAlmostEqual(CalculateWaterViscosity(20.0), 1.002e-3, 5)
        self.assertAlmostEqual(CreateWaterViscosityTable(5.0).GetValue(20.0), 5.0, 10)
        for element in ("UPwSmallStrainElement", "SmallStrainUPwDiffOrderElement"):
            flows = {}
            for temperature in (20.0, 55.0):
                problem = _Problem((2, 1), element=element, solver={"water_viscosity" : True})
                last = 4 if "Diff" in element else 2
                problem.Initialize()
                problem.FixDisplacements()
                problem.Fix(KM.TEMPERATURE, value=temperature)
                problem.Fix(KM.WATER_PRESSURE, lambda i, j: i == 0, 1.0e5)
                problem.Fix(KM.WATER_PRESSURE, lambda i, j: i == last, 0.0)
                problem.Step(1.0e12)
                flows[temperature] = problem.model_part.GetElement(1).CalculateOnIntegrationPoints(Geo.FLUID_FLUX_VECTOR, problem.model_part.ProcessInfo)[0][0]
                # The pressure is negative in compression: the water goes to the smallest compression
                self.assertAlmostEqual(flows[temperature] / (-1.0e-16 * 1.0e5 / (1.0e-3 * CalculateWaterViscosity(temperature) / CalculateWaterViscosity(20.0))), 1.0, 5)
            self.assertAlmostEqual(flows[55.0] / flows[20.0], 2.0, delta=0.01)

    def test_unsaturated(self):
        # Without suction it is the saturated solution
        saturated, unsaturated = _solve_heated_column("monolithic"), _solve_heated_column("monolithic", **VAN_GENUCHTEN)
        for variable in (KM.TEMPERATURE, KM.WATER_PRESSURE, KM.DISPLACEMENT_Y):
            self.assertLess(np.abs(saturated.GetAll(variable) - unsaturated.GetAll(variable)).max(), 1.0e-8 * np.abs(saturated.GetAll(variable)).max())
        # With suction, the heat capacity and the conductivity are the ones of the water that remains
        suction = 3.0e6
        saturation = 0.05 + 0.95 * (1.0 + (suction / 1.0e6)**1.5)**(-0.5 / 1.5)
        for law, expected in ((VAN_GENUCHTEN, saturation), ({}, 1.0)):
            problem = _Problem((1, 1), **law)
            problem.Initialize()
            problem.Fix(KM.WATER_PRESSURE)
            for node in problem.model_part.Nodes: node.SetSolutionStepValue(KM.WATER_PRESSURE, suction)
            problem.Step(10.0)
            matrix, vector = KM.Matrix(), KM.Vector()
            coupled = problem.solver.solving_strategy.GetModelPart().GetElement(2)
            coupled.CalculateLocalSystem(matrix, vector, problem.model_part.ProcessInfo)
            capacity = sum(matrix[i, j] for i in range(12, 16) for j in range(12, 16)) * 10.0
            self.assertAlmostEqual(capacity / (0.3 * expected * 1000.0 * 4200.0 + 0.7 * 2700.0 * 800.0), 1.0, 8)
            # Of a gradient along the axis X, with the quarter of the area of each node
            gradient = np.array([node.X for node in coupled.GetNodes()])
            block = np.array([[matrix[i, j] for j in range(12, 16)] for i in range(12, 16)])
            conductivity = gradient @ block @ gradient - capacity / 10.0 / 3.0
            self.assertAlmostEqual(conductivity / (0.3 * expected * 0.6 + 0.7 * 3.0), 1.0, 5)

    def test_gallery_ventilation(self):
        """The suction of the wall ends in equilibrium with the humidity of the air (Kelvin)"""
        temperature, humidity = 20.0, 95.0
        problem = _Problem((4, 1), lambda x, y: (0.1 * x, 0.1 * y), THERMAL_EXPANSION_COEFFICIENT_SOLID=None, THERMAL_EXPANSION_COEFFICIENT_WATER=None, VAPOUR_TRANSFER_COEFFICIENT=1.0e-2,
            PERMEABILITY_XX=1.0e-17, PERMEABILITY_YY=1.0e-17, **{**VAN_GENUCHTEN, "VAN_GENUCHTEN_AIR_ENTRY_PRESSURE" : 1.0e7})
        for node in problem.model_part.Nodes:
            node.SetSolutionStepValue(KM.TEMPERATURE, temperature)
            node.SetSolutionStepValue(Geo.AIR_HUMIDITY, humidity)
        problem.AddCondition("PwVapourFluxCondition2D2N", [problem.nodes[0, 1], problem.nodes[0, 0]])
        problem.Initialize()
        problem.FixDisplacements()
        problem.Fix(KM.TEMPERATURE)

        # Evaporation of a wet wall, and the matrix of a dry one
        condition, process_info = problem.model_part.GetCondition(1), problem.model_part.ProcessInfo
        matrix, vector, second = KM.Matrix(), KM.Vector(), KM.Vector()
        condition.CalculateLocalSystem(matrix, vector, process_info)
        kelvin = temperature + 273.15
        vapour_density = 2339.0 * 0.018015 / (8.3145 * kelvin) # Saturated, at 20 degrees
        self.assertAlmostEqual(-sum(vector) / (1.0e-2 * vapour_density * 0.05 / 1000.0 * 0.1), 1.0, 2)
        for node in problem.model_part.Nodes: node.SetSolutionStepValue(KM.WATER_PRESSURE, 2.0e6)
        condition.CalculateLocalSystem(matrix, vector, process_info)
        problem.nodes[0, 0].SetSolutionStepValue(KM.WATER_PRESSURE, 2.0e6 + 1.0e2)
        condition.CalculateRightHandSide(second, process_info)
        for i in range(2): self.assertAlmostEqual((vector[i] - second[i]) / 1.0e2 / matrix[i, 1], 1.0, 4)
        for node in problem.model_part.Nodes: node.SetSolutionStepValue(KM.WATER_PRESSURE, 0.0)

        suction = -1000.0 * 8.31446262 * kelvin / 0.01801528 * math.log(0.01 * humidity)
        history = []
        for dt in np.geomspace(1.0e2, 1.0e9, 60):
            problem.Step(dt)
            history.append(problem.Get(KM.WATER_PRESSURE, 0, 0))
        self.assertTrue(all(b > a * (1.0 - 1.0e-8) for a, b in zip(history, history[1:])))
        self.assertVectorAlmostEqual(problem.GetAll(KM.WATER_PRESSURE) / suction, [1.0] * 10, 5)

    def test_biot_tensor(self):
        """Strains of a free element with pressure, with different coefficients along and across the bedding"""
        biot = [0.9, 0.9, 0.6, 0.0, 0.0, 0.0]
        problem = _Problem((1, 1, 1), BIOT_COEFFICIENT=None, BIOT_COEFFICIENT_VECTOR=KM.Vector(biot), PERMEABILITY_XX=1.0e-30, PERMEABILITY_YY=1.0e-30, PERMEABILITY_ZZ=1.0e-30)
        problem.Initialize()
        for d, variable in enumerate((KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.DISPLACEMENT_Z)): problem.Fix(variable, lambda *i, d=d: i[d] == 0)
        problem.Fix(KM.TEMPERATURE)
        problem.Step(1.0, lambda: problem.Fix(KM.TEMPERATURE, value=10.0))
        pressure = -problem.Get(KM.WATER_PRESSURE, 0, 0, 0)
        stress = pressure * np.array(biot[:3])
        strains = ((1.0 + 0.25) * stress - 0.25 * stress.sum()) / 50.0e6 + 1.0e-4
        self.assertVectorAlmostEqual(np.array(problem.nodes[1, 1, 1].GetSolutionStepValue(KM.DISPLACEMENT)) / strains, [1.0] * 3, 6)
        # Mass of water
        mean = sum(biot[:3]) / 3.0
        content = np.dot(biot[:3], strains) + pressure * ((mean - 0.3) / 2.0e10 + 0.3 / 2.0e9) - 3.0 * ((mean - 0.3) * 1.0e-5 + 0.3 * 1.0e-4) * 10.0
        self.assertAlmostEqual(content / 3.0e-4, 0.0, 6)

    def test_point_heat_source(self):
        """J.R. Booker, C. Savvidou, Consolidation around a point heat source, IJNAMG 9, 1985"""
        inner, outer, rings, sectors = 0.02, 20.0, 36, 8
        permeability, heat = 2.0e-17, 100.0
        problem = _Problem((rings, sectors), lambda x, y: (inner * (outer / inner)**x * math.cos(0.5 * math.pi * y), inner * (outer / inner)**x * math.sin(0.5 * math.pi * y)), "UPwSmallStrainAxisymmetricElement",
            PERMEABILITY_XX=permeability, PERMEABILITY_YY=permeability, **INCOMPRESSIBLE)
        weights = np.cos(0.5 * math.pi * np.arange(sectors + 1) / sectors) * np.array([0.5] + [1.0] * (sectors - 1) + [0.5])
        weights /= weights.sum()
        for j, weight in enumerate(weights.tolist()):
            node = problem.nodes[0, j]
            problem.AddCondition("GeoThermalPointFluxCondition2D1N", [node])
            node.SetSolutionStepValue(Geo.NORMAL_HEAT_FLUX, 0.5 * heat * weight) # Half of the space
        problem.Initialize()
        problem.Fix(KM.DISPLACEMENT_X, lambda i, j: j == sectors or i == rings)
        problem.Fix(KM.DISPLACEMENT_Y, lambda i, j: j == 0 or i == rings)
        problem.Fix(KM.WATER_PRESSURE, lambda i, j: i == rings)
        problem.Fix(KM.TEMPERATURE, lambda i, j: i == rings)
        for duration in np.geomspace(20.0, 2.0e4, 50): problem.Step(duration)

        shear, lame = 50.0e6 / 2.5, 50.0e6 * 0.25 / (1.25 * 0.5)
        conductivity = 0.3 * 0.6 + 0.7 * 3.0
        diffusivity = conductivity / (0.3 * 1000.0 * 4200.0 + 0.7 * 2700.0 * 800.0)
        consolidation = permeability * (lame + 2.0 * shear) / 1.0e-3
        expansion = 3.0 * (0.3 * 1.0e-4 + 0.7 * 1.0e-5)
        factor = expansion * (lame + 2.0 * shear) - 3.0e-5 * (lame + 2.0 * shear / 3.0)
        number_of_checks = 0
        for i in range(rings + 1):
            r = inner * (outer / inner)**(i / rings)
            if not 0.15 < r < 1.0: continue
            number_of_checks += 1
            f = lambda c: math.erfc(r / (2.0 * math.sqrt(c * problem.time)))
            steady = heat / (4.0 * math.pi * conductivity * r)
            scale = heat / (4.0 * math.pi * conductivity * 0.15)
            pressure = factor / (1.0 - consolidation / diffusivity) * steady * (f(diffusivity) - f(consolidation))
            for j in (0, 3, sectors):
                self.assertAlmostEqual(problem.Get(KM.TEMPERATURE, i, j) / scale, steady * f(diffusivity) / scale, delta=0.02)
                self.assertAlmostEqual(-problem.Get(KM.WATER_PRESSURE, i, j) / (factor * scale), pressure / (factor * scale), delta=0.02)
        self.assertGreater(number_of_checks, 5)

    def test_analysis(self):
        """With the files of an analysis"""
        names = {"mdpa" : "thm_column.mdpa", "materials" : "thm_materials.json"}
        source = _Problem((1, 4))
        main = source.model_part
        for name, condition in (("bottom", lambda i, j: j == 0), ("top", lambda i, j: j == 4)):
            main.CreateSubModelPart(name).AddNodes([node.Id for index, node in source.nodes.items() if condition(*index)])
        KM.ModelPartIO("thm_column", KM.IO.WRITE | KM.IO.MESH_ONLY).WriteModelPart(main)
        with open(names["mdpa"]) as file: text = file.read()
        with open(names["mdpa"], "w") as file: file.write(re.sub("Begin Properties 1.*?End Properties", "Begin Properties 1\nEnd Properties", text, flags=re.DOTALL))
        materials = {"properties" : [{"model_part_name" : "soil.domain", "properties_id" : 1, "Material" : {"constitutive_law" : {"name" : "GeoLinearElasticPlaneStrain2DLaw"},
            "Variables" : {**GROUND, "RETENTION_LAW" : "SaturatedLaw", "GEO_DRAINAGE_TYPE" : "FULLY_COUPLED"}, "Tables" : {}}}]}
        with open(names["materials"], "w") as file: json.dump(materials, file)
        for name in names.values(): self.addCleanup(DeleteFileIfExisting, name)
        scalar = lambda part, variable, value: {"python_module" : "apply_scalar_constraint_table_process", "kratos_module" : "KratosMultiphysics.GeoMechanicsApplication", "process_name" : "ApplyScalarConstraintTableProcess",
            "Parameters" : {"model_part_name" : "soil." + part, "variable_name" : variable, "is_fixed" : True, "value" : value, "table" : 0}}
        vector = lambda part, active: {"python_module" : "apply_vector_constraint_table_process", "kratos_module" : "KratosMultiphysics.GeoMechanicsApplication", "process_name" : "ApplyVectorConstraintTableProcess",
            "Parameters" : {"model_part_name" : "soil." + part, "variable_name" : "DISPLACEMENT", "active" : active, "is_fixed" : active, "value" : [0.0, 0.0, 0.0], "table" : [0, 0, 0]}}
        results = []
        for coupling_type in ("monolithic", "staggered"):
            parameters = {"problem_data" : {"problem_name" : "thm", "start_time" : 0.0, "end_time" : 4.0e5, "echo_level" : 0, "parallel_type" : "OpenMP", "number_of_threads" : 1},
                "solver_settings" : {"solver_type" : "U_Pw_T", "coupling_type" : coupling_type, "model_part_name" : "soil", "domain_size" : 2, "model_import_settings" : {"input_type" : "mdpa", "input_filename" : "thm_column"},
                    "material_import_settings" : {"materials_filename" : names["materials"]}, "time_stepping" : {"time_step" : 1.0e5, "max_delta_time_factor" : 1.0}, "reduction_factor" : 1.0, "increase_factor" : 1.0,
                    "problem_domain_sub_model_part_list" : ["domain"], "processes_sub_model_part_list" : ["bottom", "top"], "body_domain_sub_model_part_list" : ["domain"]},
                "processes" : {"constraints_process_list" : [vector("domain", [True, False, True]), vector("bottom", [True, True, True]), scalar("top", "WATER_PRESSURE", 0.0), scalar("bottom", "TEMPERATURE", 50.0)]}}
            model = KM.Model()
            GeoMechanicsAnalysis(model, KM.Parameters(json.dumps(parameters))).Run()
            nodes = model["soil"].Nodes
            results.append([node.GetSolutionStepValue(variable) for variable in (KM.TEMPERATURE, KM.WATER_PRESSURE, Geo.TOTAL_DISPLACEMENT_Y) for node in nodes])
        self.assertGreater(max(results[0][:10]), 49.9)
        self.assertGreater(max(results[0][20:]), 0.0)
        scale = np.array([50.0] * 10 + [np.abs(results[0][10:20]).max()] * 10 + [np.abs(results[0][20:]).max()] * 10)
        self.assertVectorAlmostEqual(np.array(results[0]) / scale, (np.array(results[1]) / scale).tolist(), 3)


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
