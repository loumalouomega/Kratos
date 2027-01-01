"""Functions shared by the tests of the constitutive laws in meshes."""
import math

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
