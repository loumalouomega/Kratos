import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.ContactStructuralMechanicsApplication as CSMA
import KratosMultiphysics.KratosUnittest as KratosUnittest

import math
import quadratic_mortar_test_utilities as test_utilities

def _invert(matrix, dimension):
    """ The inverse of a small matrix """
    if dimension == 2:
        det = matrix[0][0]*matrix[1][1] - matrix[0][1]*matrix[1][0]
        return [[matrix[1][1]/det, -matrix[0][1]/det], [-matrix[1][0]/det, matrix[0][0]/det]]
    cofactors = [[matrix[(i + 1)%3][(j + 1)%3]*matrix[(i + 2)%3][(j + 2)%3] - matrix[(i + 1)%3][(j + 2)%3]*matrix[(i + 2)%3][(j + 1)%3] for j in range(3)] for i in range(3)]
    det = sum(matrix[0][j]*cofactors[0][j] for j in range(3))
    return [[cofactors[j][i]/det for j in range(3)] for i in range(3)]

class TestQuadraticMeshTying(KratosUnittest.TestCase):
    """ Two blocks with non matching meshes, tied with quadratic mortar conditions. The slave block is the top one """

    def setUp(self):
        KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)

    def _create_analysis(self, dimension, initial_configuration_correction = False, variable_name = "DISPLACEMENT", solver_parameters = "{}", consider_tessellation = None):
        self.model = KM.Model()
        process_parameters = KM.Parameters("""{
            "model_part_name"             : "Structure",
            "mesh_tying_model_part"       : {"0" : ["Interface"]},
            "assume_master_slave"         : {"0" : ["Slave"]},
            "consider_quadratic_geometry" : true
        }""")
        if initial_configuration_correction:
            process_parameters.AddEmptyValue("initial_configuration_correction").SetBool(True)
        if consider_tessellation is not None:
            process_parameters.AddEmptyValue("consider_tessellation").SetBool(consider_tessellation)
        process_parameters.AddEmptyValue("variable_name").SetString(variable_name)
        mortar_type = "ComponentsMeshTying" if variable_name == "DISPLACEMENT" else "ScalarMeshTying"
        analysis = test_utilities.create_analysis(self.model, dimension, mortar_type, "mesh_tying_process", process_parameters, solver_parameters)
        self.main_model_part = self.model["Structure"]
        self.main_model_part.ProcessInfo[KM.DOMAIN_SIZE] = dimension
        return analysis

    def _create_blocks(self, slave_element, master_element, slave_divisions, master_divisions, slave_mapping, master_mapping, **block_options):
        properties = test_utilities.create_elastic_properties(self.main_model_part, 1.0e3, 0.3)
        self.master_nodes, last = test_utilities.create_block(self.main_model_part, master_element, master_divisions, (0, 0), master_mapping, properties, **block_options)
        self.slave_nodes, last = test_utilities.create_block(self.main_model_part, slave_element, slave_divisions, last, slave_mapping, properties, **block_options)
        self.slave_interface = [node for key, node in self.slave_nodes.items() if key[-1] == 0]
        self.master_interface = [node for key, node in self.master_nodes.items() if key[-1] == 2*master_divisions[-1]]
        self.exterior = [node for key, node in self.slave_nodes.items() if key[-1] == 2*slave_divisions[-1]]
        self.exterior += [node for key, node in self.master_nodes.items() if key[-1] == 0]
        self.main_model_part.CreateSubModelPart("Interface").AddNodes([node.Id for node in self.slave_interface + self.master_interface])
        self.main_model_part.CreateSubModelPart("Slave").AddNodes([node.Id for node in self.slave_interface])

    def _impose_displacement(self, displacement):
        """ Imposes the displacement on the faces parallel to the interface """
        for node in self.exterior:
            node.SetSolutionStepValue(KM.DISPLACEMENT, displacement(node))
            for variable in (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.DISPLACEMENT_Z):
                node.Fix(variable)

    def _check_displacement(self, displacement, tolerance):
        error = 0.0
        for node in self.main_model_part.Nodes:
            solution = node.GetSolutionStepValue(KM.DISPLACEMENT)
            error = max(error, max(abs(a - b) for a, b in zip(solution, displacement(node))))
        self.assertLess(error, tolerance)

    def _patch_test(self, slave_element, master_element, slave_divisions, master_divisions, consider_tessellation = None):
        """ Uniaxial tension. The exact solution is linear, with constant stress

        Keyword arguments:
        consider_tessellation -- If it is not given the default of the process is used
        """
        dimension = len(slave_divisions)

        # The interior nodes are moved, so the facets are not rectangles. The interface is at the height 1
        def mapping(xi, amplitude, height):
            x = xi[:]
            for i in range(dimension - 1):
                bubble = 1.0
                for v in xi[:dimension - 1]:
                    bubble *= 4.0*v*(1.0 - v)
                x[i] += amplitude*(1.0 - 0.4*i)*bubble
            x[-1] += height
            return x
        analysis = self._create_analysis(dimension, consider_tessellation = consider_tessellation)
        self._create_blocks(slave_element, master_element, slave_divisions, master_divisions, lambda xi: mapping(xi, 0.05, 1.0), lambda xi: mapping(xi, -0.07, 0.0))

        strain = 1.0e-3
        def displacement(node):
            x = [node.X0, node.Y0, node.Z0]
            return [strain*(x[i] if i == dimension - 1 else -0.3*x[i]) if i < dimension else 0.0 for i in range(3)]
        self._impose_displacement(displacement)
        analysis.Run()

        self._check_displacement(displacement, 1.0e-8*strain)
        for condition in self.main_model_part.Conditions:
            if "Mortar" in condition.Info():
                self.assertEqual(condition.Properties[CSMA.CONSIDER_TESSELLATION], consider_tessellation is not False) # By default is true

        # The Lagrange multiplier is the constant traction
        scale_factor = self.main_model_part.ProcessInfo[KM.SCALE_FACTOR]
        nodes = self.slave_interface
        if slave_element in ("3D10N", "3D15N", "3D20N"): # Only the corners have a multiplier
            nodes = [node for key, node in self.slave_nodes.items() if key[-1] == 0 and all(k%2 == 0 for k in key)]
        for node in nodes:
            traction = scale_factor*node.GetSolutionStepValue(KM.VECTOR_LAGRANGE_MULTIPLIER)
            for i in range(dimension):
                self.assertAlmostEqual(abs(traction[i]), 1.0e3*strain if i == dimension - 1 else 0.0, delta=1.0e-7)

    def _rigid_motion_test(self, slave_element, master_element, slave_divisions, master_divisions, angle):
        """ Rigid motion of two blocks with a curved interface. There must be no stress. The rotation needs the correction of the initial configuration """
        dimension = len(slave_divisions)
        def mapping(xi, is_slave):
            interface = 1.0 + 0.15*math.sin(2.5*xi[0]) + (0.1*math.cos(2.0*xi[1] + xi[0]) if dimension == 3 else 0.0)
            x = xi[:]
            x[-1] = interface + xi[-1]*(2.0 - interface) if is_slave else xi[-1]*interface
            return x
        analysis = self._create_analysis(dimension, angle != 0.0)
        self._create_blocks(slave_element, master_element, slave_divisions, master_divisions, lambda xi: mapping(xi, True), lambda xi: mapping(xi, False),
            element_name = "TotalLagrangianElement", straight_sides = False)

        axis = 2 if dimension == 2 else 1
        i, j = [(1, 2), (2, 0), (0, 1)][axis]
        c, s = math.cos(angle), math.sin(angle)
        def displacement(node):
            x = [node.X0, node.Y0, node.Z0]
            # The boundary displacement is imposed in one step, and with larger values the Newton iterations of the tetrahedra do not converge
            u = [0.02, -0.01, 0.03 if dimension == 3 else 0.0]
            u[i] += (c - 1.0)*x[i] - s*x[j]
            u[j] += s*x[i] + (c - 1.0)*x[j]
            return u
        self._impose_displacement(displacement)
        analysis.Run()
        self._check_displacement(displacement, 1.0e-10)

        # The conditions conserve the linear and the angular momentum for any Lagrange multiplier
        for node in self.slave_interface:
            node.SetSolutionStepValue(KM.VECTOR_LAGRANGE_MULTIPLIER, [math.sin(3.0*node.Id), math.cos(5.0*node.Id), math.sin(7.0*node.Id) if dimension == 3 else 0.0])
        force, moment, reference = [0.0]*3, [0.0]*3, 0.0
        for condition in self.main_model_part.GetSubModelPart("ComputingContact").Conditions:
            if condition.Is(KM.ACTIVE):
                rhs, lhs = KM.Vector(), KM.Matrix()
                condition.CalculateLocalSystem(lhs, rhs, self.main_model_part.ProcessInfo)
                geometry = condition.GetGeometry()
                nodes = [node for node in geometry.GetGeometryPart(1)] + [node for node in geometry.GetGeometryPart(0)]
                for i_node, node in enumerate(nodes):
                    f = [rhs[i_node*dimension + d] if d < dimension else 0.0 for d in range(3)]
                    x = [node.X, node.Y, node.Z]
                    for d in range(3):
                        a, b = (d + 1)%3, (d + 2)%3
                        force[d] += f[d]
                        moment[d] += x[a]*f[b] - x[b]*f[a]
                        reference += abs(f[d])
        for d in range(3):
            self.assertLess(abs(force[d]), 1.0e-10*reference)
            if angle != 0.0:
                self.assertLess(abs(moment[d]), 1.0e-10*reference)

    def _condensation_test(self, slave_element, master_element, slave_divisions, master_divisions, variable_name = "DISPLACEMENT"):
        """ The solution with the condensed LM must be the one of the saddle point system, for a non linear problem with a curved interface """
        dimension = len(slave_divisions)
        def mapping(xi, is_slave):
            interface = 1.0 + 0.1*math.sin(2.5*xi[0]) + (0.05*math.cos(2.0*xi[1] + xi[0]) if dimension == 3 else 0.0)
            x = xi[:]
            x[-1] = interface + xi[-1]*(2.0 - interface) if is_slave else xi[-1]*interface
            return x
        def displacement(node):
            x = [node.X0, node.Y0, node.Z0]
            height = x[dimension - 1]/2.0
            u = [0.03*height*(1.0 + x[0]), 0.02*height*x[0], 0.0]
            u[dimension - 1] += 0.04*height*(1.0 - 0.5*x[0])
            return u

        lm_variable = KM.VECTOR_LAGRANGE_MULTIPLIER if variable_name == "DISPLACEMENT" else KM.SCALAR_LAGRANGE_MULTIPLIER
        solutions = []
        for condense in ("false", "true"):
            solver_parameters = """{"contact_settings" : {"fallback_if_dual_lm_not_valid" : false, "condense_mesh_tying" : """ + condense + "}}"
            analysis = self._create_analysis(dimension, False, variable_name, solver_parameters)
            self._create_blocks(slave_element, master_element, slave_divisions, master_divisions, lambda xi: mapping(xi, True), lambda xi: mapping(xi, False),
                element_name = "TotalLagrangianElement", straight_sides = False)
            self._impose_displacement(displacement)
            if variable_name != "DISPLACEMENT": # The other components of the slave interface are not tied
                for node in self.slave_interface:
                    node.Fix(KM.DISPLACEMENT_X)
            analysis.Run()
            self.assertEqual("MixedULM" in str(analysis._GetSolver()._GetLinearSolver()) or "Mixed displacement" in str(analysis._GetSolver()._GetLinearSolver()), condense == "true")
            u = [v for node in self.main_model_part.Nodes for v in node.GetSolutionStepValue(KM.DISPLACEMENT)]
            lm = [node.GetSolutionStepValue(lm_variable) for node in self.slave_interface]
            if variable_name == "DISPLACEMENT":
                lm = [v for value in lm for v in value]
            solutions.append((u, lm))

        for values, reference in zip(solutions[1], solutions[0]):
            norm = max(abs(v) for v in reference)
            self.assertGreater(norm, 1.0e-4)
            self.assertLess(max(abs(a - b) for a, b in zip(values, reference)), 1.0e-10*norm)

    def _mapped_points_test(self, element, slave_divisions, master_divisions):
        """ The slave interface is flat and the plane of the master is inclined, with a gap. The points are mapped along the slave normal,
        so the difference between the mortar operators applied to the coordinates of the slave and of the master has no tangential part """
        dimension = len(slave_divisions)
        def mapping(xi, is_slave):
            if is_slave:
                return xi[:]
            x = [1.6*v - 0.3 for v in xi]
            x[-1] = xi[-1] - 1.05 - 0.2*(x[0] - 0.5)
            return x

        analysis = self._create_analysis(dimension)
        self._create_blocks(element, element, slave_divisions, master_divisions, lambda xi: mapping(xi, True), lambda xi: mapping(xi, False))
        analysis.Initialize()
        solver = analysis._GetSolver()
        analysis.time = solver.AdvanceInTime(analysis.time)
        analysis.InitializeSolutionStep()

        weights = {}
        residuals = {}
        for condition in self.main_model_part.Conditions:
            if "Mortar" not in condition.Info():
                continue
            lhs = KM.Matrix()
            rhs = KM.Vector()
            condition.CalculateLocalSystem(lhs, rhs, self.main_model_part.ProcessInfo)
            slave_nodes = list(condition.GetGeometry().GetGeometryPart(0))
            master_nodes = list(condition.GetGeometry().GetGeometryPart(1))
            # The DoFs are the ones of the master, the slave and the LM. In the quadratic geometries only the corner nodes have LM
            number_of_nodes = len(master_nodes) + len(slave_nodes)
            for i, slave_node in enumerate(slave_nodes[:lhs.Size1()//dimension - number_of_nodes]):
                row = dimension*(number_of_nodes + i)
                residual = residuals.setdefault(slave_node.Id, [0.0]*dimension)
                for j, node in enumerate(master_nodes + slave_nodes):
                    value = lhs[row, dimension*j]
                    if j < len(master_nodes):
                        weights[slave_node.Id] = weights.get(slave_node.Id, 0.0) + value
                    for d, coordinate in enumerate([node.X, node.Y, node.Z][:dimension]):
                        residual[d] += value*coordinate
        self.assertGreater(len(weights), 0)
        weight = max(abs(v) for v in weights.values())
        for residual in residuals.values():
            self.assertGreater(abs(residual[-1]), 0.0)
            for d in range(dimension - 1):
                self.assertLess(abs(residual[d]), 1.0e-12*weight)

    def test_mapped_points_line2(self):
        self._mapped_points_test("2D4N", (3, 1), (4, 1))

    def test_mapped_points_tri3(self):
        self._mapped_points_test("3D4N", (2, 2, 1), (3, 3, 1))

    def test_mapped_points_quad4(self):
        self._mapped_points_test("3D8N", (2, 2, 1), (3, 3, 1))

    def test_mapped_points_line3(self):
        self._mapped_points_test("2D8N", (3, 1), (4, 1))

    def test_mapped_points_quad8(self):
        self._mapped_points_test("3D20N", (2, 2, 1), (3, 3, 1))

    def test_condensation_line2(self):
        self._condensation_test("2D4N", "2D4N", (5, 2), (4, 2))

    def test_condensation_line3(self):
        self._condensation_test("2D8N", "2D8N", (3, 1), (2, 1))

    def test_condensation_line3_scalar(self):
        self._condensation_test("2D8N", "2D8N", (3, 1), (2, 1), "DISPLACEMENT_Y")

    def test_condensation_tri3(self):
        self._condensation_test("3D4N", "3D4N", (3, 2, 1), (2, 3, 1))

    def test_condensation_tri6(self):
        self._condensation_test("3D10N", "3D10N", (3, 2, 1), (2, 3, 1))

    def test_condensation_quad8(self):
        self._condensation_test("3D20N", "3D20N", (3, 2, 1), (2, 3, 1))

    def test_condensation_quad8_scalar(self):
        self._condensation_test("3D20N", "3D20N", (3, 2, 1), (2, 3, 1), "DISPLACEMENT_Z")

    def test_condensation_quad9(self):
        self._condensation_test("3D27N", "3D27N", (3, 2, 1), (2, 3, 1))

    def _apply_lateral_traction(self, divisions, stress):
        """ The slave nodes on the perimeter of the interface are tied, so they cannot be fixed and need the forces of the lateral faces """
        dimension = len(divisions)
        load_variable, name = (SMA.LINE_LOAD, "LineLoadCondition2D") if dimension == 2 else (SMA.SURFACE_LOAD, "SurfaceLoadCondition3D")
        keys = {node.Id: key for key, node in self.slave_nodes.items()}
        properties = self.main_model_part.GetProperties(1)
        lateral_model_part = self.model.CreateModelPart("Lateral")
        for node in self.slave_nodes.values():
            lateral_model_part.AddNode(node)
        forces = {}
        for element in self.main_model_part.Elements:
            nodes = list(element.GetNodes())
            if nodes[0].Id not in keys:
                continue
            for direction in range(dimension - 1):
                for side, sign in ((0, -1.0), (2*divisions[direction], 1.0)):
                    face = {keys[node.Id]: node for node in nodes if keys[node.Id][direction] == side}
                    corners = [key for key in face if all(k%2 == 0 for k in key)]
                    if len(corners) < dimension:
                        continue
                    if len(corners) == 4: # In order around the face
                        center = [sum(k)/4.0 for k in zip(*corners)]
                        i, j = [i for i in range(3) if i != direction]
                        corners.sort(key = lambda key: math.atan2(key[j] - center[j], key[i] - center[i]))
                    ordered = corners[:]
                    for i in range(len(corners) if dimension == 3 else 1):
                        ordered.append(tuple((a + b)//2 for a, b in zip(corners[i], corners[(i + 1)%len(corners)])))
                    if len(face) == 9:
                        ordered.append(tuple(sum(k)//4 for k in zip(*corners)))
                    for key in ordered:
                        node = face[key]
                        node.SetSolutionStepValue(load_variable, [sign*v for v in stress([node.X0, node.Y0, node.Z0][:dimension])[direction]] + [0.0]*(3 - dimension))
                    condition = lateral_model_part.CreateNewCondition(name + str(len(face)) + "N", lateral_model_part.NumberOfConditions() + 1, [face[key].Id for key in ordered], properties)
                    rhs = KM.Vector()
                    condition.CalculateRightHandSide(rhs, self.main_model_part.ProcessInfo)
                    for i, key in enumerate(ordered):
                        force = forces.setdefault(key, [0.0]*3)
                        for k in range(dimension):
                            force[k] += rhs[dimension*i + k]
        for i, (key, force) in enumerate(forces.items()):
            self.slave_nodes[key].SetSolutionStepValue(SMA.POINT_LOAD, force)
            self.main_model_part.CreateNewCondition("PointLoadCondition" + str(dimension) + "D1N", i + 1, [self.slave_nodes[key].Id], properties)

    def _calculate_error_norms(self, displacement, gradient):
        """ The norms L2 and H1 (seminorm) of the error of the displacements """
        dimension = self.main_model_part.ProcessInfo[KM.DOMAIN_SIZE]
        l2, h1 = 0.0, 0.0
        for element in self.main_model_part.Elements:
            geometry = element.GetGeometry()
            x = [[node.X0, node.Y0, node.Z0][:dimension] for node in geometry]
            u = [list(node.GetSolutionStepValue(KM.DISPLACEMENT))[:dimension] for node in geometry]
            values = geometry.ShapeFunctionsValues()
            weights = element.CalculateOnIntegrationPoints(KM.INTEGRATION_WEIGHT, self.main_model_part.ProcessInfo)
            self.assertEqual(len(weights), geometry.IntegrationPointsNumber())
            for g, weight in enumerate(weights):
                DN = geometry.ShapeFunctionDerivatives(1, g)
                local_gradient = [[sum(u[n][i]*DN[n, j] for n in range(len(u))) for j in range(dimension)] for i in range(dimension)]
                jacobian = [[sum(x[n][i]*DN[n, j] for n in range(len(x))) for j in range(dimension)] for i in range(dimension)]
                inverse = _invert(jacobian, dimension)
                position = [sum(values[g, n]*x[n][i] for n in range(len(x))) for i in range(dimension)]
                exact, exact_gradient = displacement(position), gradient(position)
                for i in range(dimension):
                    l2 += weight*(sum(values[g, n]*u[n][i] for n in range(len(u))) - exact[i])**2
                    for j in range(dimension):
                        h1 += weight*(sum(local_gradient[i][k]*inverse[k][j] for k in range(dimension)) - exact_gradient[i][j])**2
        return math.sqrt(l2), math.sqrt(h1)

    def _calculate_errors(self, slave_element, master_element, slave_divisions, master_divisions, curved, refinements, derivative):
        """ Returns the errors for several meshes. The exact displacement is the gradient of an harmonic function, so it does not need
        body forces and the stress is twice the shear modulus times the gradient of the displacement

        Keyword arguments:
        derivative -- The derivatives of the harmonic function, the arguments are the coordinates and the order in each direction
        """
        dimension = len(slave_divisions)
        def displacement(x):
            return [derivative(x, [int(k == i) for k in range(dimension)]) for i in range(dimension)]
        def gradient(x):
            return [[derivative(x, [int(k == i) + int(k == j) for k in range(dimension)]) for j in range(dimension)] for i in range(dimension)]
        def mapping(xi, is_slave):
            interface = 0.5 + (0.06*math.sin(2.5*xi[0]) + (0.04*math.cos(2.0*xi[1] + xi[0]) if dimension == 3 else 0.0) if curved else 0.0)
            x = xi[:]
            x[-1] = interface + xi[-1]*(1.0 - interface) if is_slave else xi[-1]*interface
            return x

        errors = []
        for n in refinements:
            analysis = self._create_analysis(dimension, False, "DISPLACEMENT", """{"contact_settings" : {"fallback_if_dual_lm_not_valid" : false, "condense_mesh_tying" : true}}""")
            self._create_blocks(slave_element, master_element, [n*v for v in slave_divisions], [n*v for v in master_divisions], lambda xi: mapping(xi, True), lambda xi: mapping(xi, False), straight_sides = not curved)
            # All the boundary is fixed, except the slave nodes of the interface, which are tied
            for nodes, divisions in ((self.slave_nodes, slave_divisions), (self.master_nodes, master_divisions)):
                for key, node in nodes.items():
                    is_boundary = any(k in (0, 2*n*d) for k, d in zip(key[:-1], divisions)) or key[-1] == (2*n*divisions[-1] if nodes is self.slave_nodes else 0)
                    if is_boundary and not (nodes is self.slave_nodes and key[-1] == 0):
                        node.SetSolutionStepValue(KM.DISPLACEMENT, displacement([node.X0, node.Y0, node.Z0][:dimension]) + [0.0]*(3 - dimension))
                        for variable in (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.DISPLACEMENT_Z):
                            node.Fix(variable)
            shear_modulus = 1.0e3/(2.0*(1.0 + 0.3))
            self._apply_lateral_traction([n*v for v in slave_divisions], lambda x: [[2.0*shear_modulus*v for v in row] for row in gradient(x)])
            analysis.Run()
            errors.append(self._calculate_error_norms(displacement, gradient))
        return errors

    @staticmethod
    def _smooth_function(x, orders):
        """ The derivatives of cos(a0 x0 + 0.3) cos(a1 x1 + 0.2) exp(b x2). In 2D the second factor is not considered """
        a = [0.9, 0.6][:len(x) - 1]
        b = math.sqrt(sum(v*v for v in a))
        value = 1.0e-3*b**orders[-1]*math.exp(b*x[-1])
        for v, y, order, phase in zip(a, x, orders, (0.3, 0.2)):
            value *= v**order*math.cos(v*y + phase + 0.5*math.pi*order)
        return value

    @staticmethod
    def _cubic_function(x, orders):
        """ The derivatives of x^3 - 3 x z^2 + 2 z^3 - 6 y^2 z + 3 x y z. In 2D only the first two terms are considered """
        terms = [(1.0, (3, 0)), (-3.0, (1, 2))] if len(x) == 2 else [(1.0, (3, 0, 0)), (-3.0, (1, 0, 2)), (2.0, (0, 0, 3)), (-6.0, (0, 2, 1)), (3.0, (1, 1, 1))]
        value = 0.0
        for coefficient, exponents in terms:
            for y, exponent, order in zip(x, exponents, orders):
                coefficient *= math.perm(exponent, order)*(y**(exponent - order) if exponent >= order else 0.0)
            value += 1.0e-3*coefficient
        return value

    def _linear_traction_test(self, slave_element, master_element, slave_divisions, master_divisions, tolerance = 1.0e-12):
        """ The exact solution is quadratic with a linear stress, only reproduced if the multipliers reproduce a linear traction """
        for error in self._calculate_errors(slave_element, master_element, slave_divisions, master_divisions, False, (1,), self._cubic_function)[0]:
            self.assertLess(error, tolerance)

    def _convergence_test(self, slave_element, master_element, slave_divisions, master_divisions, refinements):
        """ Optimal order of convergence with a curved interface, h^3 in the norm L2 and h^2 in the norm H1 """
        coarse, fine = self._calculate_errors(slave_element, master_element, slave_divisions, master_divisions, True, refinements, self._smooth_function)
        for error_coarse, error_fine, order in zip(coarse, fine, (3.0, 2.0)):
            self.assertGreater(math.log(error_coarse/error_fine)/math.log(refinements[1]/refinements[0]), 0.95*order)

    def test_linear_traction_line3(self):
        self._linear_traction_test("2D8N", "2D8N", (2, 1), (5, 1))

    def test_linear_traction_tri6(self):
        # The integration points of the tetrahedra have 8 digits, so their stiffness has a relative error of 5e-9. Without tying the error is the same
        self._linear_traction_test("3D10N", "3D10N", (3, 2, 1), (2, 3, 1), 1.0e-10)

    def test_linear_traction_quad8(self):
        self._linear_traction_test("3D20N", "3D20N", (3, 2, 1), (2, 3, 1))

    def test_linear_traction_quad9(self):
        self._linear_traction_test("3D27N", "3D27N", (3, 2, 1), (2, 3, 1))

    def test_convergence_line3(self):
        self._convergence_test("2D8N", "2D8N", (3, 2), (2, 1), (4, 8))

    def test_convergence_tri6(self):
        self._convergence_test("3D10N", "3D10N", (2, 1, 1), (1, 2, 1), (1, 2))

    def test_convergence_quad8(self):
        self._convergence_test("3D20N", "3D20N", (2, 1, 1), (1, 2, 1), (1, 2))

    def test_convergence_quad9(self):
        self._convergence_test("3D27N", "3D27N", (2, 1, 1), (1, 2, 1), (1, 2))

    def test_translation_line3(self):
        self._rigid_motion_test("2D6N", "2D9N", (3, 1), (2, 1), 0.0)

    def test_translation_quad8(self):
        self._rigid_motion_test("3D20N", "3D20N", (3, 2, 1), (2, 3, 1), 0.0)

    def test_translation_tri6(self):
        self._rigid_motion_test("3D10N", "3D10N", (3, 2, 1), (2, 3, 1), 0.0)

    def test_translation_quad9(self):
        self._rigid_motion_test("3D27N", "3D27N", (3, 2, 1), (2, 3, 1), 0.0)

    def test_rotation_line3(self):
        self._rigid_motion_test("2D8N", "2D8N", (3, 1), (2, 1), 0.05)

    def test_rotation_tri6(self):
        self._rigid_motion_test("3D10N", "3D10N", (3, 2, 1), (2, 3, 1), 0.05)

    def test_rotation_quad8(self):
        self._rigid_motion_test("3D20N", "3D20N", (3, 2, 1), (2, 3, 1), 0.05)

    def test_rotation_quad9(self):
        self._rigid_motion_test("3D27N", "3D27N", (3, 2, 1), (2, 3, 1), 0.05)

    def test_patch_line3_line3(self):
        self._patch_test("2D6N", "2D6N", (3, 2), (2, 1))
        self._patch_test("2D8N", "2D9N", (2, 1), (3, 2))

    def test_patch_line3_line2(self):
        self._patch_test("2D8N", "2D3N", (3, 1), (2, 2))

    def test_patch_tri6_tri6(self):
        self._patch_test("3D15N", "3D15N", (3, 3, 1), (2, 2, 1))
        self._patch_test("3D10N", "3D10N", (3, 3, 1), (2, 2, 1))

    def test_patch_no_tessellation_tri6_tri6(self):
        self._patch_test("3D10N", "3D10N", (2,2,1), (3,2,1), False)

    def test_patch_no_tessellation_quad8_quad8(self):
        self._patch_test("3D20N", "3D20N", (2,2,1), (3,2,1), False)

    def test_patch_tri6_tri3(self):
        self._patch_test("3D10N", "3D4N", (2, 2, 1), (3, 3, 1))

    def test_patch_quad8_quad8(self):
        self._patch_test("3D20N", "3D20N", (3, 3, 1), (2, 2, 1))

    def test_patch_quad8_quad4(self):
        self._patch_test("3D20N", "3D8N", (2, 2, 1), (3, 3, 1))

    def test_patch_quad9_quad9(self):
        self._patch_test("3D27N", "3D27N", (3, 3, 1), (2, 2, 1))

    def test_patch_quad9_quad4(self):
        self._patch_test("3D27N", "3D8N", (2, 2, 1), (3, 3, 1))

if __name__ == '__main__':
    KratosUnittest.main()
