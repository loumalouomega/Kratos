"""Functions shared by the tests of the constitutive laws in meshes."""
import math
import numpy as np

import KratosMultiphysics as KM


def NewtonResiduals(strategy, model_part, maximum_iterations=15, tolerance=0.0):
    """Solves a step with a strategy that does one iteration in each call, and returns the residual of each one."""
    residuals = []
    for _ in range(maximum_iterations):
        strategy.SolveSolutionStep()
        residual = strategy.GetSystemVector()
        residuals.append(math.sqrt(sum(residual[node.GetDof(variable).EquationId]**2 for node in model_part.Nodes
            for variable in (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.DISPLACEMENT_Z) if node.HasDofFor(variable) and not node.IsFixed(variable))))
        if residuals[-1] < max(tolerance, 1.0e-11 * max(residuals)): break
    return residuals


def QuadraticConstant(residuals):
    """Constant C of r_(k+1) = C r_k^2 in the last iteration before the rounding errors, with the residuals relative to the first one."""
    relative = [r / residuals[0] for r in residuals if r > 1.0e-10 * residuals[0]]
    return relative[-1] / relative[-2]**2


def CreateStrategy(model_part):
    scheme = KM.ResidualBasedIncrementalUpdateStaticScheme()
    builder_and_solver = KM.ResidualBasedBlockBuilderAndSolver(KM.SkylineLUFactorizationSolver())
    strategy = KM.ResidualBasedNewtonRaphsonStrategy(model_part, scheme, KM.ResidualCriteria(1.0e-30, 1.0e-30), builder_and_solver, 1, True, False, True)
    strategy.SetEchoLevel(0)
    strategy.Initialize()
    return strategy


def CreateModelPart(domain_size, nodes, element_name, connectivities, law, parameters):
    """Model part with displacements, reactions and point loads. Nodes and elements are numbered from 1."""
    from KratosMultiphysics.ConstitutiveLawsApplication.material_point_analysis import CreateMaterial
    import KratosMultiphysics.StructuralMechanicsApplication as SMA
    model = KM.Model()
    model_part = model.CreateModelPart("Main")
    model_part.ProcessInfo[KM.DOMAIN_SIZE] = domain_size
    for variable in (KM.DISPLACEMENT, KM.REACTION, KM.VOLUME_ACCELERATION, SMA.POINT_LOAD):
        model_part.AddNodalSolutionStepVariable(variable)
    model_part.SetBufferSize(3)
    constitutive_law, properties = CreateMaterial(law, KM.Parameters(parameters))
    properties[KM.CONSTITUTIVE_LAW] = constitutive_law
    if domain_size == 2 and not properties.Has(KM.THICKNESS): properties[KM.THICKNESS] = 1.0
    model_part.AddProperties(properties)
    for i, node in enumerate(nodes):
        model_part.CreateNewNode(i + 1, *node, *([0.0] * (3 - len(node))))
    for i, connectivity in enumerate(connectivities):
        model_part.CreateNewElement(element_name, i + 1, [int(n) for n in connectivity], properties)
    for component in ("X", "Y", "Z")[:domain_size]:
        KM.VariableUtils().AddDof(KM.KratosGlobals.GetVariable("DISPLACEMENT_" + component), KM.KratosGlobals.GetVariable("REACTION_" + component), model_part)
    return model, model_part


class IntegrationPoint:
    """One integration point with the parameters that an element gives to the law."""

    def __init__(self, law, parameters, temperature=293.15):
        from KratosMultiphysics.ConstitutiveLawsApplication.material_point_analysis import CreateMaterial
        self.model = KM.Model()
        model_part = self.model.CreateModelPart("Main")
        model_part.AddNodalSolutionStepVariable(KM.TEMPERATURE)
        model_part.AddNodalSolutionStepVariable(KM.PRESSURE)
        coordinates = ((0, 0, 0), (2, 0, 0), (2, 1, 0), (0, 1, 0), (0, 0, 3), (2, 0, 3), (2, 1, 3), (0, 1, 3))
        for i, x in enumerate(coordinates):
            model_part.CreateNewNode(i + 1, *map(float, x))
        self.nodes = model_part.Nodes
        KM.VariableUtils().SetVariable(KM.TEMPERATURE, temperature, self.nodes)
        self.geometry = model_part.CreateNewGeometry("Hexahedra3D8", 17, list(range(1, 9)))
        self.N = KM.Vector(8)
        shape_functions = self.geometry.ShapeFunctionsValues()
        for i in range(8):
            self.N[i] = shape_functions[2, i] # Third integration point
        self.law, self.properties = CreateMaterial(law, KM.Parameters(parameters))
        self.process_info = KM.ProcessInfo()
        self.law.InitializeMaterial(self.properties, self.geometry, self.N)

    def Call(self, F=None, strain=None, function="CalculateMaterialResponsePK2"):
        parameters = self.CreateParameters(F, strain)
        getattr(self.law, function)(parameters)
        return np.array(self.stress), np.array(self.tangent)

    def CreateParameters(self, F=None, strain=None):
        size = self.law.GetStrainSize()
        dimension = 2 if size == 3 else 3 # Size of the deformation gradient
        self.strain, self.stress, self.tangent, self.F = KM.Vector(size, 0.0), KM.Vector(size, 0.0), KM.Matrix(size, size, 0.0), KM.Matrix(dimension, dimension, 0.0)
        options = KM.Flags()
        options.Set(KM.ConstitutiveLaw.COMPUTE_STRESS, True)
        options.Set(KM.ConstitutiveLaw.COMPUTE_CONSTITUTIVE_TENSOR, True)
        options.Set(KM.ConstitutiveLaw.USE_ELEMENT_PROVIDED_STRAIN, strain is not None)
        F = np.eye(dimension) if F is None else np.array(F)
        for i in range(dimension):
            for j in range(dimension):
                self.F[i, j] = F[i, j]
        if strain is not None:
            for i in range(size):
                self.strain[i] = strain[i]
        parameters = KM.ConstitutiveLawParameters()
        parameters.SetOptions(options)
        parameters.SetDeformationGradientF(self.F)
        parameters.SetDeterminantF(np.linalg.det(F))
        parameters.SetStrainVector(self.strain)
        parameters.SetStressVector(self.stress)
        parameters.SetConstitutiveMatrix(self.tangent)
        parameters.SetShapeFunctionsValues(self.N)
        parameters.SetProcessInfo(self.process_info)
        parameters.SetMaterialProperties(self.properties)
        parameters.SetElementGeometry(self.geometry)
        return parameters
