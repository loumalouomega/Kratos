import KratosMultiphysics as KM
import KratosMultiphysics.ContactStructuralMechanicsApplication as CSMA
import KratosMultiphysics.KratosUnittest as KratosUnittest

import math
import unittest.mock
import quadratic_mortar_test_utilities as test_utilities

class TestQuadraticContact(KratosUnittest.TestCase):
    """ Two blocks with non matching meshes, with contact between quadratic geometries. The slave block is the top one.
    The linear geometries are also checked, with the linearization of the direction of the friction """

    linear_elements = ("2D3N", "2D4N", "3D4N", "3D8N")

    def setUp(self):
        KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)

    def _create_analysis(self, dimension, formulation, normal_variation = "nodal_elemental_derivatives", solver_parameters = "{}", friction_coefficient = 0.0, penalty = 1.0e10, is_linear = False, consistent_friction_direction = True, integration_order = 2, consider_tessellation = False):
        self.model = KM.Model()
        process_parameters = KM.Parameters("""{
            "model_part_name"             : "Structure",
            "contact_model_part"          : {"0" : ["Interface"]},
            "assume_master_slave"         : {"0" : ["Slave"]},
            "consider_quadratic_geometry" : true
        }""")
        if is_linear:
            process_parameters["consider_quadratic_geometry"].SetBool(False)
            process_parameters.AddEmptyValue("consistent_friction_direction").SetBool(consistent_friction_direction)
        process_parameters.AddEmptyValue("integration_order").SetInt(integration_order)
        process_parameters.AddEmptyValue("consider_tessellation").SetBool(consider_tessellation)
        process_parameters.AddEmptyValue("normal_variation").SetString(normal_variation)
        process_parameters.AddEmptyValue("contact_type").SetString({"Components" : "FrictionlessComponents", "Frictional" : "Frictional"}.get(formulation.replace("Penalty", ""), "Frictionless"))
        process = "penalty_contact_process" if "Penalty" in formulation else "alm_contact_process"
        mortar_type = {"ALM" : "ALMContactFrictionless", "Components" : "ALMContactFrictionlessComponents", "Penalty" : "PenaltyContactFrictionless", "PenaltyFrictional" : "PenaltyContactFrictional", "Frictional" : "ALMContactFrictional"}[formulation]
        if "Frictional" in formulation:
            process_parameters.AddValue("friction_coefficients", KM.Parameters("""{"0" : 0.0}"""))
            process_parameters["friction_coefficients"]["0"].SetDouble(friction_coefficient)
            if formulation == "Frictional":
                process_parameters.AddEmptyValue("slip_augmentation_coefficient").SetDouble(1.0) # The sliding nodes can stick again
            else:
                process_parameters.AddEmptyValue("tangent_factor").SetDouble(1.0) # The same penalty in both directions
        if "Penalty" in formulation:
            process_parameters.AddValue("advanced_ALM_parameters", KM.Parameters("""{"manual_ALM" : true}"""))
            process_parameters["advanced_ALM_parameters"].AddDouble("penalty", penalty)
        solver_parameters = KM.Parameters(solver_parameters)
        if formulation in ("Components", "Frictional"): # The transformed multipliers of the mid nodes are coupled with the corners
            solver_parameters.RecursivelyAddMissingParameters(KM.Parameters("""{"contact_settings" : {"mixed_ulm_solver_parameters" : {"allow_triangular_dual_lm" : true}}}"""))
        analysis = test_utilities.create_analysis(self.model, dimension, mortar_type, process, process_parameters, solver_parameters.WriteJsonString())
        self.main_model_part = self.model["Structure"]
        self.main_model_part.ProcessInfo[KM.DOMAIN_SIZE] = dimension
        return analysis

    def _create_blocks(self, slave_element, master_element, slave_divisions, master_divisions, slave_mapping, master_mapping, **block_options):
        properties = test_utilities.create_elastic_properties(self.main_model_part, 1.0e3, 0.3)
        self.master_nodes, last = test_utilities.create_block(self.main_model_part, master_element, master_divisions, (0, 0), master_mapping, properties, **block_options)
        self.slave_nodes, last = test_utilities.create_block(self.main_model_part, slave_element, slave_divisions, last, slave_mapping, properties, **block_options)
        self.slave_interface = [node for key, node in self.slave_nodes.items() if key[-1] == 0]
        self.master_interface = [node for key, node in self.master_nodes.items() if key[-1] == 2*master_divisions[-1]]
        self.slave_exterior = [node for key, node in self.slave_nodes.items() if key[-1] == 2*slave_divisions[-1]]
        self.master_exterior = [node for key, node in self.master_nodes.items() if key[-1] == 0]
        interface = self.main_model_part.CreateSubModelPart("Interface")
        interface.AddNodes([node.Id for node in self.slave_interface + self.master_interface])
        slave = self.main_model_part.CreateSubModelPart("Slave")
        slave.AddNodes([node.Id for node in self.slave_interface])
        if slave_element in self.linear_elements and len(slave_divisions) == 3: # From the nodes the process only creates triangles
            test_utilities.create_interface_conditions(interface, master_element, self.master_nodes, master_divisions, 2*master_divisions[-1], False, properties)
            test_utilities.create_interface_conditions(slave, slave_element, self.slave_nodes, slave_divisions, 0, True, properties)
            interface.AddConditions([condition.Id for condition in slave.Conditions])

    def _impose_displacement(self, displacement):
        """ Imposes the displacement on the faces parallel to the interface """
        for node in self.slave_exterior + self.master_exterior:
            node.SetSolutionStepValue(KM.DISPLACEMENT, displacement(node))
            for variable in (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.DISPLACEMENT_Z):
                node.Fix(variable)

    def _patch_test(self, slave_element, master_element, slave_divisions, master_divisions, formulation = "ALM", penalty = 1.0e10, distortion = 1.0, integration_order = 2, consider_tessellation = False):
        """ Uniaxial compression on the direction normal to the interface, which is not aligned with the axes. Returns the error of the displacement

        Keyword arguments:
        distortion -- Factor for the distortion of the faces. The shape functions of the master are not polynomials on distorted quadrilaterals,
            so the integration has an error proportional to the fourth power of the distortion. With 1.0 the error of the pressure is 1.3e-8 in the quad9
        """
        dimension = len(slave_divisions)
        c, s = math.cos(0.4), math.sin(0.4)
        def rotate(x):
            if dimension == 2:
                return [c*x[0] - s*x[1], s*x[0] + c*x[1], 0.0]
            y = [x[0], c*x[1] - s*x[2], s*x[1] + c*x[2]]
            return [c*y[0] + s*y[2], y[1], -s*y[0] + c*y[2]]
        def rotate_back(x):
            if dimension == 2:
                return [c*x[0] + s*x[1], -s*x[0] + c*x[1], 0.0]
            y = [c*x[0] - s*x[2], x[1], s*x[0] + c*x[2]]
            return [y[0], c*y[1] + s*y[2], -s*y[1] + c*y[2]]

        # The interior nodes are moved, so the facets are not rectangles
        def mapping(xi, amplitude, height):
            x = xi[:]
            for i in range(dimension - 1):
                bubble = 1.0
                for v in xi[:dimension - 1]:
                    bubble *= 4.0*v*(1.0 - v)
                x[i] += amplitude*(1.0 - 0.4*i)*bubble
            x[-1] += height
            return rotate(x)
        analysis = self._create_analysis(dimension, formulation, penalty = penalty, is_linear = slave_element in self.linear_elements, integration_order = integration_order, consider_tessellation = consider_tessellation)
        self._create_blocks(slave_element, master_element, slave_divisions, master_divisions, lambda xi: mapping(xi, 0.05*distortion, 1.0), lambda xi: mapping(xi, -0.07*distortion, 0.0))

        strain = -1.0e-3
        def displacement(node):
            x = rotate_back([node.X0, node.Y0, node.Z0])
            return rotate([strain*(x[i] if i == dimension - 1 else -0.3*x[i]) if i < dimension else 0.0 for i in range(3)])
        self._impose_displacement(displacement)
        analysis.Run()

        error = 0.0
        for node in self.main_model_part.Nodes:
            solution = node.GetSolutionStepValue(KM.DISPLACEMENT)
            error = max(error, max(abs(a - b) for a, b in zip(solution, displacement(node))))
        if formulation == "Penalty": # The error is the penetration
            return error
        self.assertLess(error, 1.0e-8*abs(strain))
        for condition in self.main_model_part.Conditions:
            if "Mortar" in condition.Info():
                self.assertEqual(condition.Properties[CSMA.CONSIDER_TESSELLATION], consider_tessellation)

        # The Lagrange multiplier is the constant pressure. The contact is integrated on the deformed area
        scale_factor = self.main_model_part.ProcessInfo[KM.SCALE_FACTOR]
        pressure = 1.0e3*strain/(1.0 - 0.3*strain)**(dimension - 1)
        for node in self.slave_interface:
            self.assertTrue(node.Is(KM.ACTIVE))
            if formulation == "ALM":
                self.assertAlmostEqual(scale_factor*node.GetSolutionStepValue(CSMA.LAGRANGE_MULTIPLIER_CONTACT_PRESSURE), pressure, delta = 1.0e-8)
            else:
                traction = rotate_back(scale_factor*node.GetSolutionStepValue(KM.VECTOR_LAGRANGE_MULTIPLIER))
                for i in range(dimension):
                    self.assertAlmostEqual(abs(traction[i]), abs(pressure) if i == dimension - 1 else 0.0, delta = 1.0e-8)
        return error

    def _penalty_patch_test(self, slave_element, master_element, slave_divisions, master_divisions, penalties = (1.0e10, 1.0e11)):
        """ The penetration is inversely proportional to the penalty, so the exact solution is the limit """
        errors = [self._patch_test(slave_element, master_element, slave_divisions, master_divisions, "Penalty", penalty) for penalty in penalties]
        self.assertLess(errors[1], 1.0e-8)
        self.assertGreater(errors[0]/errors[1], 8.0)

    def _friction_test(self, slave_element, master_element, slave_divisions, master_divisions, friction_coefficient, slip, small_increment = None):
        """ A block is compressed over a bigger one and then moved parallel to the interface in several steps, in a direction not aligned with the mesh

        Keyword arguments:
        slip -- If the friction is exceeded. Otherwise the block must stick
        small_increment -- The movement on each step. If it is not given all the nodes must slide, or stick, in the whole movement
        """
        dimension = len(slave_divisions)
        direction = [1.0, 0.0, 0.0] if dimension == 2 else [math.cos(0.6), math.sin(0.6), 0.0]
        analysis = self._create_analysis(dimension, "Frictional", friction_coefficient = friction_coefficient, solver_parameters = """{"max_iteration" : 15}""", is_linear = slave_element in self.linear_elements)
        self._create_blocks(slave_element, master_element, slave_divisions, master_divisions, lambda xi: xi[:-1] + [xi[-1]], lambda xi: [2.0*v - 0.5 for v in xi[:-1]] + [xi[-1] - 1.0])
        self._impose_displacement(lambda node: [0.0, 0.0, 0.0])

        analysis.Initialize()
        solver = analysis._GetSolver()
        scale_factor = self.main_model_part.ProcessInfo[KM.SCALE_FACTOR]
        solutions = []
        for step in range(5):
            analysis.time = solver.AdvanceInTime(analysis.time)
            # When it sticks the last steps have the same load, and the block must not move
            movement = (small_increment or 5.0e-3)*(step + 1) if slip else 1.0e-4*min(step, 2)
            for node in self.slave_exterior:
                displacement = [movement*d for d in direction]
                displacement[dimension - 1] = -1.0e-3
                node.SetSolutionStepValue(KM.DISPLACEMENT, displacement)
            analysis.InitializeSolutionStep()
            solver.Predict()
            self.assertTrue(solver.SolveSolutionStep())
            analysis.FinalizeSolutionStep()
            solutions.append([v for node in self.main_model_part.Nodes for v in node.GetSolutionStepValue(KM.DISPLACEMENT)])

            # The law of Coulomb on each node
            for node in self.slave_interface:
                if node.IsNot(KM.ACTIVE):
                    continue
                multiplier = node.GetSolutionStepValue(KM.VECTOR_LAGRANGE_MULTIPLIER)
                normal = node.GetSolutionStepValue(KM.NORMAL)
                pressure = scale_factor*sum(a*b for a, b in zip(multiplier, normal))
                friction = [scale_factor*a - pressure*b for a, b in zip(multiplier, normal)]
                pressure = abs(pressure)
                norm_friction = math.sqrt(sum(v*v for v in friction))
                self.assertLess(norm_friction, friction_coefficient*pressure*(1.0 + 1.0e-6))
                if step < 2 and not slip:
                    continue
                if small_increment is None:
                    self.assertEqual(node.Is(KM.SLIP), slip)
                weighted_slip = node.GetSolutionStepValue(CSMA.WEIGHTED_SLIP)
                if node.Is(KM.SLIP):
                    self.assertAlmostEqual(norm_friction, friction_coefficient*pressure, delta = 1.0e-6*pressure)
                    # The friction is opposed to the movement of the slave
                    norm_slip = math.sqrt(sum(v*v for v in weighted_slip))
                    self.assertAlmostEqual(sum(a*b for a, b in zip(friction, weighted_slip))/(norm_friction*norm_slip), 1.0, delta = 1.0e-6)
                    if small_increment is None:
                        self.assertAlmostEqual(abs(sum(a*b for a, b in zip(friction, direction)))/norm_friction, 1.0, delta = 1.0e-2)
                else:
                    self.assertLess(max(abs(v) for v in weighted_slip), 1.0e-12)

        # Global equilibrium
        reactions = [[sum(node.GetSolutionStepValue(KM.REACTION)[i] for node in nodes) for i in range(3)] for nodes in (self.slave_exterior, self.master_exterior)]
        for a, b in zip(*reactions):
            self.assertAlmostEqual(a, -b, delta = 1.0e-9)
        if small_increment is not None:
            return
        if slip:
            total_friction = [reactions[0][i] for i in range(dimension - 1)]
            # The interface is not completely flat after the deformation. With the law of Coulomb on each node the difference is at most its slope
            slope = max(math.sqrt(sum(v*v for v in normal[:dimension - 1]))/abs(normal[dimension - 1]) for normal in (list(node.GetSolutionStepValue(KM.NORMAL)) for node in self.slave_interface))
            self.assertLess(slope, 1.0e-2)
            self.assertAlmostEqual(math.sqrt(sum(v*v for v in total_friction))/abs(reactions[0][dimension - 1]), friction_coefficient, delta = 1.1*slope)
            self.assertGreater(sum(a*b for a, b in zip(total_friction, direction)), 0.0)
        else:
            # The definition of the slip changes when the block stops, which only gives a small variation the first time
            self.assertLess(max(abs(a - b) for a, b in zip(solutions[3], solutions[2])), 1.0e-9)
            self.assertLess(max(abs(a - b) for a, b in zip(solutions[4], solutions[3])), 1.0e-12)

    def _create_curved_blocks(self, slave_element, master_element, slave_divisions, master_divisions, master_size = 1.0):
        """ Two blocks with curved surfaces, which touch at one point """
        dimension = len(slave_divisions)
        def mapping(xi, is_slave):
            x = [(2.0*v - 1.0)*(1.0 if is_slave else master_size) for v in xi[:-1]]
            slave_height = 0.25*x[0]**2 + (0.15*x[1]**2 + 0.1*x[0]*x[1] if dimension == 3 else 0.0)
            master_height = -0.1*x[0]**2 + 0.05*x[0] - (0.05*x[1]**2 if dimension == 3 else 0.0)
            return x + [slave_height + xi[-1]*(1.0 - slave_height) if is_slave else -1.0 + xi[-1]*(1.0 + master_height)]
        self._create_blocks(slave_element, master_element, slave_divisions, master_divisions, lambda xi: mapping(xi, True), lambda xi: mapping(xi, False),
            element_name = "TotalLagrangianElement", straight_sides = False)

    def _penalty_friction_test(self, slave_element, master_element, slave_divisions, master_divisions):
        """ A block is compressed over a bigger one and moved parallel to the interface, in one step. The solution approaches the one of the multipliers when the penalty increases.
        It is not exactly the same limit, because the penalty is applied to the gap of each pair, and not to the sum of the pairs of the node """
        dimension = len(slave_divisions)
        for friction_coefficient in (0.1, 10.0): # With the second one the block must stick
            slip = friction_coefficient < 1.0
            movement = 5.0e-3 if slip else 1.0e-4
            reactions = []
            for formulation, penalty in (("Frictional", None), ("PenaltyFrictional", 1.0e5), ("PenaltyFrictional", 1.0e6)):
                analysis = self._create_analysis(dimension, formulation, friction_coefficient = friction_coefficient, penalty = penalty or 1.0e10, solver_parameters = """{"max_iteration" : 15}""", is_linear = slave_element in self.linear_elements)
                self._create_blocks(slave_element, master_element, slave_divisions, master_divisions, lambda xi: xi[:-1] + [xi[-1]], lambda xi: [2.0*v - 0.5 for v in xi[:-1]] + [xi[-1] - 1.0])
                self._impose_displacement(lambda node: [0.0, 0.0, 0.0])
                analysis.Initialize()
                solver = analysis._GetSolver()
                analysis.time = solver.AdvanceInTime(analysis.time)
                displacement = [movement] if dimension == 2 else [movement*math.cos(0.6), movement*math.sin(0.6)]
                displacement += [-1.0e-3] + [0.0]*(3 - dimension)
                for node in self.slave_exterior:
                    node.SetSolutionStepValue(KM.DISPLACEMENT, displacement)
                analysis.InitializeSolutionStep()
                solver.Predict()
                self.assertTrue(solver.SolveSolutionStep())
                analysis.FinalizeSolutionStep()
                for node in self.slave_interface:
                    if node.Is(KM.ACTIVE):
                        self.assertEqual(node.Is(KM.SLIP), slip)
                forces = [[sum(node.GetSolutionStepValue(KM.REACTION)[i] for node in nodes) for i in range(dimension)] for nodes in (self.slave_exterior, self.master_exterior)]
                for a, b in zip(*forces):
                    self.assertAlmostEqual(a, -b, delta = 1.0e-9)
                if slip: # Opposed to the movement, with the law of Coulomb. The difference is the slope of the deformed interface
                    for a, b in zip(forces[0][:-1], displacement):
                        self.assertAlmostEqual(a, - friction_coefficient*forces[0][-1]*b/movement, delta = -2.0e-3*forces[0][-1])
                reactions.append(forces[0])
            self.assertGreater(max(abs(v) for v in reactions[0][:-1]), 1.0e-3)
            reference = max(abs(v) for v in reactions[0])
            errors = [max(abs(a - b) for a, b in zip(reaction, reactions[0]))/reference for reaction in reactions[1:]]
            self.assertLess(errors[1], 7.0e-2, msg = str(errors))
            self.assertGreater(errors[0]/errors[1], 5.0, msg = str(errors))

    def _rotated_mapping(self, xi):
        """ The master mesh is bigger than the slave one and rotated, so the faces do not match """
        x, y = (2.4*v - 1.2 for v in xi[:-1])
        return [0.5 + math.cos(0.5)*x - math.sin(0.5)*y, 0.5 + math.sin(0.5)*x + math.cos(0.5)*y, xi[-1] - 1.0]

    def _solve_linear_pairs(self, master_element, slave_divisions, master_divisions, formulation, displacement, max_iteration, slave_element = "3D8N", consistent_friction_direction = False, **options):
        """ One step with linear faces. Returns if it converges, and the analysis """
        analysis = self._create_analysis(3, formulation, solver_parameters = """{"max_iteration" : %d}""" % max_iteration, is_linear = True, consistent_friction_direction = consistent_friction_direction, **options)
        self._create_blocks(slave_element, master_element, slave_divisions, master_divisions, lambda xi: xi[:], self._rotated_mapping)
        self._impose_displacement(lambda node: [0.0, 0.0, 0.0])
        analysis.Initialize()
        solver = analysis._GetSolver()
        analysis.time = solver.AdvanceInTime(analysis.time)
        for node in self.slave_exterior:
            node.SetSolutionStepValue(KM.DISPLACEMENT, displacement(node))
        analysis.InitializeSolutionStep()
        solver.Predict()
        return solver.SolveSolutionStep(), analysis

    def _normal_derivatives_tangent_test(self, formulation, slave_element = "3D8N", slave_divisions = (1,1,1), factor = 1.0, **options):
        """ The tangent of the pairs is compared with the finite differences of the residual, computing the normals again. The nodal normals also depend
        on the nodes of the neighbour faces

        Keyword arguments:
        factor -- Factor of the displacement. With several faces the derivatives of the projection on the master do not include the variation of the
                  averaged normals, with an error proportional to the gap and to the rotation of the faces, so to the square of the factor
        """
        is_converged, analysis = self._solve_linear_pairs(slave_element, slave_divisions, slave_divisions, formulation, lambda node: [factor*v for v in (4.0e-3, 2.0e-3, -3.5e-2 + 1.0e-2*node.X0 + 5.0e-3*node.Y0)], 15, slave_element, integration_order = 4, **options)
        self.assertTrue(is_converged)
        self._check_pairs_tangent(self.slave_interface + self.master_interface)

    def _check_pairs_tangent(self, nodes):
        """ Compares the LHS of the pairs with the finite differences of the residual, for the displacements of the given nodes """
        process_info = self.main_model_part.ProcessInfo
        pairs = [condition for condition in self.main_model_part.Conditions if "Mortar" in condition.Info()]
        criteria = CSMA.ALMFrictionlessMortarConvergenceCriteria()
        def update_normals():
            criteria.PreCriteria(self.main_model_part, KM.DofsArrayType(), KM.CompressedMatrix(1, 1), KM.Vector(1), KM.Vector(1))
        update_normals()
        errors = [0.0]
        values = [0.0]
        for pair in pairs:
            lhs = KM.Matrix()
            rhs = KM.Vector()
            pair.CalculateLocalSystem(lhs, rhs, process_info)
            equation_ids = pair.EquationIdVector(process_info)
            for node in nodes:
                for variable, component in ((KM.DISPLACEMENT_X, "X"), (KM.DISPLACEMENT_Y, "Y"), (KM.DISPLACEMENT_Z, "Z"))[:process_info[KM.DOMAIN_SIZE]]:
                    equation_id = node.GetDof(variable).EquationId
                    displacement = node.GetSolutionStepValue(variable)
                    coordinate = getattr(node, component)
                    residuals = []
                    for perturbation in (1.0e-6, -1.0e-6, 0.0):
                        node.SetSolutionStepValue(variable, displacement + perturbation)
                        setattr(node, component, coordinate + perturbation)
                        update_normals()
                        residuals.append(KM.Vector())
                        pair.CalculateRightHandSide(residuals[-1], process_info)
                    column = list(equation_ids).index(equation_id) if equation_id in equation_ids else None
                    for i in range(len(equation_ids)):
                        values.append(abs(residuals[1][i] - residuals[0][i])/2.0e-6)
                        errors.append(abs((0.0 if column is None else lhs[i, column]) - (residuals[1][i] - residuals[0][i])/2.0e-6))
        self.assertLess(max(errors), 1.0e-6*max(values))

    def _line_tangent_test(self, formulation, **options):
        """ The same in 2D, with several inclined faces, which overlap partially. The derivatives of the mortar operators respect to the master are not in the LHS """
        analysis = self._create_analysis(2, formulation, is_linear = True, consistent_friction_direction = False, **options)
        interface = lambda x: 0.1*math.sin(3.0*x)
        self._create_blocks("2D4N", "2D4N", (3,1), (4,1), lambda xi: [0.1 + 0.8*xi[0], interface(0.1 + 0.8*xi[0])*(1.0 - xi[1]) + xi[1]],
                            lambda xi: [xi[0], interface(xi[0])*xi[1] + xi[1] - 1.0])
        self._impose_displacement(lambda node: [0.0, 0.0, 0.0])
        analysis.Initialize()
        solver = analysis._GetSolver()
        analysis.time = solver.AdvanceInTime(analysis.time)
        for node in self.slave_exterior:
            node.SetSolutionStepValue(KM.DISPLACEMENT, [1.0e-2, -3.0e-2 + 1.0e-2*node.X0, 0.0])
        analysis.InitializeSolutionStep()
        solver.Predict()
        self.assertTrue(solver.SolveSolutionStep())
        self.assertTrue(any(node.Is(KM.ACTIVE) for node in self.slave_interface))
        self._check_pairs_tangent(self.slave_interface)

    def _normal_derivatives_convergence_test(self, formulation):
        """ With compression only the increments of the normals are almost zero """
        is_converged, analysis = self._solve_linear_pairs("3D8N", (3,3,1), (4,4,1), formulation, lambda node: [0.0, 0.0, -1.0e-3], 6, integration_order = 4)
        self.assertTrue(is_converged)

    def _integration_order_test(self, master_element, formulation):
        """ With a slave of four nodes some overlaps are one single triangle, where the dual shape functions need more than the three integration points of the default order.
        The conditions without the linearization of the direction of the friction. The master mesh is rotated """
        friction_coefficient = 0.1
        is_converged, analysis = self._solve_linear_pairs(master_element, (3,3,1), (4,4,1), formulation, lambda node: [4.0e-3, 2.0e-3, -1.0e-3], 15, friction_coefficient = friction_coefficient, integration_order = 4)
        self.assertTrue(is_converged)
        analysis.FinalizeSolutionStep()

        reactions = [[sum(node.GetSolutionStepValue(KM.REACTION)[i] for node in nodes) for i in range(3)] for nodes in (self.slave_exterior, self.master_exterior)]
        for a, b in zip(*reactions):
            self.assertAlmostEqual(a, -b, delta = 1.0e-9)
        # Without friction only the slope of the deformed interface gives a tangent force
        friction = friction_coefficient if formulation == "Frictional" else 0.0
        self.assertAlmostEqual(math.hypot(*reactions[0][:2])/abs(reactions[0][2]), friction, delta = 1.0e-2)

    def _newton_test(self, slave_element, master_element, slave_divisions, master_divisions, formulation, perturbed = False, load_steps = 1):
        """ Two curved surfaces in contact with large displacements. The iterations must converge quadratically once the active set is fixed

        Keyword arguments:
        perturbed -- The order is computed with one iteration from several perturbations of the solution. In 3D with friction there are too few
                     iterations with the final active set and the same error constant
        load_steps -- The iterations of the last one are checked
        """
        dimension = len(slave_divisions)
        analysis = self._create_analysis(dimension, formulation, solver_parameters = """{"max_iteration" : 1, "contact_settings" : {"inner_loop_iterations" : 1}}""", friction_coefficient = 0.1, is_linear = slave_element in self.linear_elements)
        self._create_curved_blocks(slave_element, master_element, slave_divisions, master_divisions)
        def displacement(node, factor = 1.0/load_steps):
            if node.Y < 0.0 and dimension == 2 or node.Z < 0.0 and dimension == 3:
                return [0.0, 0.0, 0.0]
            return [factor*v for v in ([0.02, -0.02, 0.0] if dimension == 2 else [0.02, 0.01, -0.08])]
        self._impose_displacement(displacement)

        # The iterations are done one by one
        analysis.Initialize()
        solver = analysis._GetSolver()
        analysis.time = 0.0
        for load_step in range(1, load_steps + 1):
            analysis.time = solver.AdvanceInTime(analysis.time)
            self._impose_displacement(lambda node: displacement(node, load_step/load_steps))
            analysis.InitializeSolutionStep()
            solver.Predict()
            solutions, active_sets = [], []
            for _ in range(12):
                solver.SolveSolutionStep()
                solutions.append([v for node in self.main_model_part.Nodes for v in node.GetSolutionStepValue(KM.DISPLACEMENT)])
                active_sets.append([(node.Is(KM.ACTIVE), node.Is(KM.SLIP)) for node in self.slave_interface])
            if load_step < load_steps:
                analysis.FinalizeSolutionStep()
        self.assertTrue(any(active for active, _ in active_sets[-1]))
        self.assertFalse(all(active for active, _ in active_sets[-1]))

        if perturbed:
            variables = [(KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.DISPLACEMENT_Z), (KM.VECTOR_LAGRANGE_MULTIPLIER_X, KM.VECTOR_LAGRANGE_MULTIPLIER_Y, KM.VECTOR_LAGRANGE_MULTIPLIER_Z)]
            dofs = [(node, variable) for node in self.main_model_part.Nodes for variable in variables[0][:dimension] if not node.IsFixed(variable)]
            multipliers = [(node, variable) for node in self.slave_interface if node.Is(KM.ACTIVE) for variable in variables[1][:dimension]]
            solution = [node.GetSolutionStepValue(variable) for node, variable in dofs + multipliers]
            scales = [1.0]*len(dofs) + [max(abs(v) for v in solution[len(dofs):])]*len(multipliers)
            errors = []
            for size in (1.0e-4, 1.0e-5):
                for i, (node, variable) in enumerate(dofs + multipliers):
                    node.SetSolutionStepValue(variable, solution[i] + size*scales[i]*math.sin(7.0*i))
                for node in self.main_model_part.Nodes:
                    node.X, node.Y, node.Z = (a + b for a, b in zip((node.X0, node.Y0, node.Z0), node.GetSolutionStepValue(KM.DISPLACEMENT)))
                solver.SolveSolutionStep()
                self.assertEqual([(node.Is(KM.ACTIVE), node.Is(KM.SLIP)) for node in self.slave_interface], active_sets[-1])
                errors.append(math.sqrt(sum(((node.GetSolutionStepValue(variable) - v)/scale)**2 for (node, variable), v, scale in zip(dofs + multipliers, solution, scales))))
            self.assertGreater(math.log10(errors[0]/errors[1]), 1.9, msg = str(errors))
            return

        # The last iterations before the round off, with the final active set
        errors = [math.sqrt(sum((a - b)**2 for a, b in zip(solution, solutions[-1]))) for solution in solutions]
        self.assertLess(errors[-2], 1.0e-12)
        orders = []
        for i in range(1, len(errors) - 1):
            if active_sets[i - 1] == active_sets[-1] and errors[i - 1] < 2.0e-2 and errors[i + 1] > 1.0e-12:
                orders.append(math.log(errors[i + 1]/errors[i])/math.log(errors[i]/errors[i - 1]))
        self.assertGreater(len(orders), 0, msg = str(errors))
        self.assertGreater(orders[-1], 1.8, msg = str(errors))

    def test_newton_alm_line3(self):
        self._newton_test("2D8N", "2D8N", (5,2), (4,2), "ALM")

    def test_newton_components_line3(self):
        self._newton_test("2D6N", "2D6N", (5,2), (4,2), "Components")

    def test_newton_frictional_line3(self):
        self._newton_test("2D8N", "2D8N", (5,2), (4,2), "Frictional")

    def test_newton_frictional_tri6(self):
        self._newton_test("3D10N", "3D10N", (3,3,1), (2,2,1), "Frictional", perturbed = True, load_steps = 2)

    def test_newton_frictional_quad8(self):
        self._newton_test("3D20N", "3D20N", (3,3,1), (2,2,1), "Frictional", perturbed = True)

    def test_newton_frictional_quad9(self):
        self._newton_test("3D27N", "3D27N", (3,3,1), (2,2,1), "Frictional", perturbed = True)

    def test_newton_frictional_line2(self):
        self._newton_test("2D4N", "2D4N", (10,4), (8,4), "Frictional", perturbed = True)

    def test_newton_frictional_tri3(self):
        self._newton_test("3D4N", "3D4N", (6,6,2), (4,4,2), "Frictional", perturbed = True)

    def test_newton_frictional_quad4(self):
        self._newton_test("3D8N", "3D8N", (5,5,2), (4,4,2), "Frictional", perturbed = True)

    def test_newton_alm_tri6(self):
        self._newton_test("3D10N", "3D10N", (3,3,1), (2,2,1), "ALM")

    def test_newton_alm_quad8(self):
        self._newton_test("3D20N", "3D20N", (3,3,1), (2,2,1), "ALM")

    def test_newton_alm_quad9(self):
        self._newton_test("3D27N", "3D27N", (3,3,1), (2,2,1), "ALM")

    def test_narrow_overlaps_quad9(self):
        """ The facets far from the contact area only have a pair in a narrow strip. Their nodes must remain open, also in the iterations """
        analysis = self._create_analysis(3, "ALM", solver_parameters = """{"max_iteration" : 10}""")
        self._create_curved_blocks("3D27N", "3D27N", (5,5,1), (4,4,1), master_size = 1.2)
        self._impose_displacement(lambda node: [0.0, 0.0, 0.0])
        analysis.Initialize()
        solver = analysis._GetSolver()
        for step in range(1, 3):
            analysis.time = solver.AdvanceInTime(analysis.time)
            for node in self.slave_exterior:
                node.SetSolutionStepValue(KM.DISPLACEMENT, [0.01*step, 0.005*step, -0.04*step])
            analysis.InitializeSolutionStep()
            solver.Predict()
            self.assertTrue(solver.SolveSolutionStep())
            analysis.FinalizeSolutionStep()

    def test_hertz_line3(self):
        """ Cylinder over a block in plane stress, compared with the solution of Hertz """
        radius, young_modulus = 1.0, 1.0e3
        def slave_mapping(xi):
            t = 2.0*xi[0] - 1.0
            x = 0.5*(0.3*t + 0.7*t**3) # Finer in the center
            bottom = radius - math.sqrt(radius**2 - x**2)
            return [x, bottom + xi[1]**1.5*(0.8 - bottom)]
        def master_mapping(xi):
            t = 2.0*xi[0] - 1.0
            return [0.7*(0.3*t + 0.7*t**3), -0.8*(1.0 - xi[1])**1.5]
        analysis = self._create_analysis(2, "ALM")
        self._create_blocks("2D8N", "2D8N", (24,9), (28,9), slave_mapping, master_mapping, straight_sides = False)
        self._impose_displacement(lambda node: [0.0, -0.01 if node.Y > 0.0 else 0.0, 0.0])
        analysis.Run()

        force = sum(node.GetSolutionStepValue(KM.REACTION_Y) for node in self.master_exterior)
        half_width = math.sqrt(8.0*force*radius/(math.pi*young_modulus))
        max_pressure = 2.0*force/(math.pi*half_width)
        scale_factor = self.main_model_part.ProcessInfo[KM.SCALE_FACTOR]
        error, reference = 0.0, 0.0
        for node in self.slave_interface:
            pressure = -scale_factor*node.GetSolutionStepValue(CSMA.LAGRANGE_MULTIPLIER_CONTACT_PRESSURE)
            analytical = max_pressure*math.sqrt(max(0.0, 1.0 - (node.X/half_width)**2))
            error += (pressure - analytical)**2
            reference += analytical**2
            if abs(node.X) > 1.2*half_width:
                self.assertFalse(node.Is(KM.ACTIVE))
        self.assertLess(math.sqrt(error/reference), 0.05)

    def test_patch_alm_line3_line3(self):
        self._patch_test("2D8N", "2D9N", (3,1), (2,1), "ALM")

    def test_patch_alm_line3_line2(self):
        self._patch_test("2D6N", "2D4N", (3,1), (2,1), "ALM")

    def test_patch_alm_tri6_tri6(self):
        self._patch_test("3D10N", "3D10N", (2,2,1), (3,2,1), "ALM")

    def test_patch_alm_tri6_tri3(self):
        self._patch_test("3D10N", "3D4N", (2,2,1), (3,2,1), "ALM")

    def test_patch_alm_quad8_quad8(self):
        self._patch_test("3D20N", "3D20N", (2,2,1), (3,2,1), "ALM")

    def test_patch_alm_quad8_quad4(self):
        self._patch_test("3D20N", "3D8N", (2,2,1), (3,2,1), "ALM")

    def test_patch_alm_quad9_quad9(self):
        self._patch_test("3D27N", "3D27N", (2,2,1), (3,2,1), distortion = 0.5)

    def test_patch_alm_quad9_quad4(self):
        self._patch_test("3D27N", "3D8N", (2,2,1), (3,2,1), "ALM")

    def test_patch_alm_tri3_quad4(self):
        self._patch_test("3D4N", "3D8N", (3,3,1), (4,4,1), "ALM", distortion = 0.0)

    def test_patch_alm_quad4_tri3(self):
        self._patch_test("3D8N", "3D4N", (3,3,1), (4,4,1), "ALM", distortion = 0.0)

    def test_patch_alm_tessellation_quad4_tri3(self):
        self._patch_test("3D8N", "3D4N", (3,3,1), (4,4,1), "ALM", distortion = 0.0, consider_tessellation = True)

    def test_patch_alm_tessellation_quad8_quad8(self):
        self._patch_test("3D20N", "3D20N", (2,2,1), (3,2,1), "ALM", consider_tessellation = True)

    def test_patch_components_tri3_quad4(self):
        self._patch_test("3D4N", "3D8N", (3,3,1), (4,4,1), "Components", distortion = 0.0)

    def test_patch_components_quad4_tri3(self):
        self._patch_test("3D8N", "3D4N", (3,3,1), (4,4,1), "Components", distortion = 0.0, integration_order = 4)

    def test_patch_components_line3_line3(self):
        self._patch_test("2D8N", "2D9N", (3,1), (2,1), "Components")

    def test_patch_components_tri6_tri6(self):
        self._patch_test("3D10N", "3D10N", (2,2,1), (3,2,1), "Components")

    def test_patch_components_quad8_quad8(self):
        self._patch_test("3D20N", "3D20N", (2,2,1), (3,2,1), "Components")

    def test_patch_components_quad9_quad9(self):
        self._patch_test("3D27N", "3D27N", (2,2,1), (3,2,1), "Components", distortion = 0.5)

    def test_patch_penalty_line3_line3(self):
        self._penalty_patch_test("2D8N", "2D9N", (3,1), (2,1))

    def test_patch_penalty_tri6_tri6(self):
        self._penalty_patch_test("3D10N", "3D10N", (2,2,1), (3,2,1))

    def test_patch_penalty_quad8_quad8(self):
        self._penalty_patch_test("3D20N", "3D20N", (2,2,1), (3,2,1))

    def test_patch_penalty_quad9_quad9(self):
        self._penalty_patch_test("3D27N", "3D27N", (2,2,1), (3,2,1), (1.0e12, 1.0e13)) # The weights of the corners are smaller

    def test_stick_line3_line3(self):
        self._friction_test("2D8N", "2D9N", (4,2), (6,2), 10.0, False)

    def test_stick_line3_line2(self):
        self._friction_test("2D6N", "2D3N", (4,2), (6,2), 10.0, False)

    def test_stick_tri6_tri6(self):
        self._friction_test("3D10N", "3D10N", (2,2,1), (3,3,1), 10.0, False)

    def test_stick_tri6_tri3(self):
        self._friction_test("3D10N", "3D4N", (2,2,1), (3,3,1), 10.0, False)

    def test_stick_quad8_quad8(self):
        self._friction_test("3D20N", "3D20N", (2,2,1), (3,3,1), 10.0, False)

    def test_stick_quad8_quad4(self):
        self._friction_test("3D20N", "3D8N", (2,2,1), (3,3,1), 10.0, False)

    def test_stick_quad9_quad9(self):
        self._friction_test("3D27N", "3D27N", (2,2,1), (3,3,1), 10.0, False)

    def test_stick_quad9_quad4(self):
        self._friction_test("3D27N", "3D8N", (2,2,1), (3,3,1), 10.0, False)

    def test_stick_line2_line2(self):
        self._friction_test("2D4N", "2D3N", (4,2), (6,2), 10.0, False)

    def test_stick_tri3_tri3(self):
        self._friction_test("3D4N", "3D4N", (3,3,1), (4,4,1), 10.0, False)

    def test_stick_tri3_quad4(self):
        self._friction_test("3D4N", "3D8N", (3,3,1), (4,4,1), 10.0, False)

    def test_stick_quad4_quad4(self):
        self._friction_test("3D8N", "3D8N", (3,3,1), (4,4,1), 10.0, False)

    def test_stick_quad4_tri3(self):
        self._friction_test("3D8N", "3D4N", (3,3,1), (4,4,1), 10.0, False)

    def test_slip_line2_line2(self):
        self._friction_test("2D4N", "2D3N", (4,2), (6,2), 0.1, True)

    def test_slip_tri3_tri3(self):
        self._friction_test("3D4N", "3D4N", (3,3,1), (4,4,1), 0.1, True)

    def test_slip_tri3_quad4(self):
        self._friction_test("3D4N", "3D8N", (3,3,1), (4,4,1), 0.1, True)

    def test_slip_quad4_quad4(self):
        self._friction_test("3D8N", "3D8N", (3,3,1), (4,4,1), 0.1, True)

    def test_slip_quad4_tri3(self):
        self._friction_test("3D8N", "3D4N", (3,3,1), (4,4,1), 0.1, True)

    def test_slip_line3_line3(self):
        self._friction_test("2D8N", "2D9N", (4,2), (6,2), 0.1, True)

    def test_slip_line3_line2(self):
        self._friction_test("2D6N", "2D3N", (4,2), (6,2), 0.1, True)

    def test_slip_tri6_tri6(self):
        self._friction_test("3D10N", "3D10N", (2,2,1), (3,3,1), 0.1, True)

    def test_slip_tri6_tri3(self):
        self._friction_test("3D10N", "3D4N", (2,2,1), (3,3,1), 0.1, True)

    def test_slip_quad8_quad8(self):
        self._friction_test("3D20N", "3D20N", (2,2,1), (3,3,1), 0.1, True)

    def test_slip_quad8_quad4(self):
        self._friction_test("3D20N", "3D8N", (2,2,1), (3,3,1), 0.1, True)

    def test_slip_quad9_quad9(self):
        self._friction_test("3D27N", "3D27N", (2,2,1), (3,3,1), 0.1, True)

    def test_slip_quad9_quad4(self):
        self._friction_test("3D27N", "3D8N", (2,2,1), (3,3,1), 0.1, True)

    def _small_slip_test(self, element, slave_divisions, master_divisions):
        """ The slip is smaller than the deformation of the blocks, and there are nodes with slip and without it """
        for increment in (1.0e-3, 3.0e-4, 1.0e-4):
            with self.subTest(increment = increment):
                self._friction_test(element, element, slave_divisions, master_divisions, 0.1, True, increment)

    def test_consistent_friction_direction_settings(self):
        """ The option is off by default, and not available with the formulations without conditions for it """
        from KratosMultiphysics.ContactStructuralMechanicsApplication import alm_contact_process
        from KratosMultiphysics.ContactStructuralMechanicsApplication import penalty_contact_process

        def create_process(process_class, settings):
            model = KM.Model()
            model.CreateModelPart("Structure").ProcessInfo[KM.DOMAIN_SIZE] = 2
            parameters = KM.Parameters("""{"model_part_name" : "Structure", "contact_type" : "Frictional"}""")
            parameters.AddMissingParameters(KM.Parameters(settings))
            return process_class(model, parameters)

        for process_class, prefix in ((alm_contact_process.ALMContactProcess, "ALM"), (penalty_contact_process.PenaltyContactProcess, "Penalty")):
            self.assertEqual(create_process(process_class, "{}")._get_condition_name(), prefix + "FrictionalMortarContact")
            self.assertEqual(create_process(process_class, """{"consistent_friction_direction" : true}""")._get_condition_name(), prefix + "ConsistentFrictionalMortarContact")
            for settings in ("""{"consistent_friction_direction" : true, "consider_quadratic_geometry" : true}""", """{"consistent_friction_direction" : true, "alternative_formulations" : {"axisymmetric" : true}}"""):
                with self.assertRaisesRegex(Exception, "consistent_friction_direction"):
                    create_process(process_class, settings)

    def test_normal_derivatives_tangent_alm_quad4_quad4(self):
        self._normal_derivatives_tangent_test("ALM")

    def test_normal_derivatives_tangent_components_quad4_quad4(self):
        self._normal_derivatives_tangent_test("Components")

    def test_normal_derivatives_tangent_alm_quad4_neighbours(self):
        self._normal_derivatives_tangent_test("ALM", "3D8N", (2,2,1), factor = 1.0e-2)

    def test_normal_derivatives_tangent_alm_tri3_neighbours(self):
        self._normal_derivatives_tangent_test("ALM", "3D4N", (2,2,1), factor = 1.0e-2)

    def test_normal_derivatives_tangent_components_quad4_neighbours(self):
        self._normal_derivatives_tangent_test("Components", "3D8N", (2,2,1), factor = 1.0e-2)

    def test_normal_derivatives_tangent_components_tri3_neighbours(self):
        self._normal_derivatives_tangent_test("Components", "3D4N", (2,2,1), factor = 1.0e-2)

    def test_normal_derivatives_tangent_penalty_quad4_neighbours(self):
        self._normal_derivatives_tangent_test("Penalty", "3D8N", (2,2,1), factor = 1.0e-2, penalty = 1.0e5)

    def test_normal_derivatives_tangent_penalty_tri3_neighbours(self):
        self._normal_derivatives_tangent_test("Penalty", "3D4N", (2,2,1), factor = 1.0e-2, penalty = 1.0e5)

    def test_normal_derivatives_tangent_alm_line2(self):
        self._line_tangent_test("ALM")

    def test_normal_derivatives_tangent_components_line2(self):
        self._line_tangent_test("Components")

    def test_normal_derivatives_tangent_penalty_line2(self):
        self._line_tangent_test("Penalty", penalty = 1.0e5)

    def test_normal_derivatives_convergence_alm_quad4(self):
        self._normal_derivatives_convergence_test("ALM")

    def test_normal_derivatives_convergence_components_quad4(self):
        self._normal_derivatives_convergence_test("Components")

    def test_friction_compression_quad4(self):
        """ The surfaces only slide because of the lateral expansion, in the radial direction. Without the option it needs more than 20 iterations """
        friction_coefficient = 0.1
        is_converged, analysis = self._solve_linear_pairs("3D8N", (3,3,1), (4,4,1), "Frictional", lambda node: [0.0, 0.0, -1.0e-3], 8, consistent_friction_direction = True, friction_coefficient = friction_coefficient, integration_order = 4)
        self.assertTrue(is_converged)
        for node in self.slave_interface:
            self.assertTrue(node.Is(KM.ACTIVE) and node.Is(KM.SLIP))
            multiplier = node.GetSolutionStepValue(KM.VECTOR_LAGRANGE_MULTIPLIER)
            normal = node.GetSolutionStepValue(KM.NORMAL)
            pressure = - sum(a*b for a, b in zip(multiplier, normal))
            friction = [a + pressure*b for a, b in zip(multiplier, normal)]
            norm_friction = math.sqrt(sum(v**2 for v in friction))
            self.assertGreater(pressure, 0.0)
            self.assertLess(abs(norm_friction/(friction_coefficient*pressure) - 1.0), 1.0e-3)
            # With the sign of the multiplier, the friction has the direction of the slip
            slip = node.GetSolutionStepValue(CSMA.WEIGHTED_SLIP)
            cosine = sum(a*b for a, b in zip(friction, slip))/(norm_friction*math.sqrt(sum(v**2 for v in slip)))
            self.assertGreater(cosine, 1.0 - 1.0e-4)

    def test_integration_order_components_quad4_quad4(self):
        self._integration_order_test("3D8N", "Components")

    def test_integration_order_components_quad4_tri3(self):
        self._integration_order_test("3D4N", "Components")

    def test_integration_order_frictional_quad4_quad4(self):
        self._integration_order_test("3D8N", "Frictional")

    def test_integration_order_frictional_quad4_tri3(self):
        self._integration_order_test("3D4N", "Frictional")

    def test_integration_order_settings(self):
        """ The order arrives to the conditions of the pairs, and there is a warning if it is not enough for the dual shape functions """
        for formulation, slave_element, integration_order, consistent, is_warning in (
            ("Components", "3D8N", 2, False, True), ("Components", "3D8N", 3, False, True), ("Components", "3D8N", 4, False, False), ("Components", "3D4N", 2, False, False),
            ("Frictional", "3D8N", 2, False, True), ("Frictional", "3D8N", 3, False, True), ("Frictional", "3D8N", 4, False, False), ("Frictional", "3D8N", 2, True, False),
            ("ALM", "3D8N", 2, False, False), ("Penalty", "3D8N", 3, False, False), ("PenaltyFrictional", "3D8N", 2, False, False)):
            with self.subTest(formulation = formulation, slave_element = slave_element, integration_order = integration_order, consistent = consistent):
                analysis = self._create_analysis(3, formulation, friction_coefficient = 0.1, is_linear = True, consistent_friction_direction = consistent, integration_order = integration_order)
                self._create_blocks(slave_element, "3D8N", (1,1,1), (1,1,1), lambda xi: xi[:], lambda xi: xi[:-1] + [xi[-1] - 1.0])
                self._impose_displacement(lambda node: [0.0, 0.0, 0.0])
                with unittest.mock.patch.object(KM.Logger, "PrintWarning") as print_warning:
                    analysis.Initialize()
                self.assertEqual(any("integration_order" in str(call) for call in print_warning.call_args_list), is_warning)
                solver = analysis._GetSolver()
                analysis.time = solver.AdvanceInTime(analysis.time)
                analysis.InitializeSolutionStep()
                pairs = [condition for condition in self.main_model_part.Conditions if "Mortar" in condition.Info()]
                self.assertGreater(len(pairs), 0)
                for condition in pairs:
                    self.assertEqual(condition.Properties[CSMA.INTEGRATION_ORDER_CONTACT], integration_order)

    def test_small_slip_line2(self):
        self._small_slip_test("2D4N", (4,2), (6,2))

    def test_small_slip_tri3(self):
        self._small_slip_test("3D4N", (3,3,1), (4,4,1))

    def test_small_slip_quad4(self):
        self._small_slip_test("3D8N", (3,3,1), (4,4,1))

    def test_small_slip_line3(self):
        self._small_slip_test("2D8N", (4,2), (6,2))

    def test_small_slip_tri6(self):
        self._small_slip_test("3D10N", (2,2,1), (3,3,1))

    def test_small_slip_quad8(self):
        self._small_slip_test("3D20N", (2,2,1), (3,3,1))

    def test_small_slip_quad9(self):
        self._small_slip_test("3D27N", (2,2,1), (3,3,1))

    def test_penalty_friction_line2_line2(self):
        self._penalty_friction_test("2D4N", "2D3N", (4,2), (6,2))

    def test_penalty_friction_tri3_tri3(self):
        self._penalty_friction_test("3D4N", "3D4N", (3,3,1), (4,4,1))

    def test_penalty_friction_tri3_quad4(self):
        self._penalty_friction_test("3D4N", "3D8N", (3,3,1), (4,4,1))

    def test_penalty_friction_quad4_quad4(self):
        self._penalty_friction_test("3D8N", "3D8N", (3,3,1), (4,4,1))

    def test_penalty_friction_quad4_tri3(self):
        self._penalty_friction_test("3D8N", "3D4N", (3,3,1), (4,4,1))

    def test_penalty_friction_line3(self):
        self._penalty_friction_test("2D8N", "2D9N", (4,2), (6,2))

    def test_penalty_friction_tri6(self):
        self._penalty_friction_test("3D10N", "3D10N", (2,2,1), (3,3,1))

    def test_penalty_friction_quad8(self):
        self._penalty_friction_test("3D20N", "3D20N", (2,2,1), (3,3,1))

    def test_penalty_friction_quad9(self):
        self._penalty_friction_test("3D27N", "3D27N", (2,2,1), (3,3,1))

if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
