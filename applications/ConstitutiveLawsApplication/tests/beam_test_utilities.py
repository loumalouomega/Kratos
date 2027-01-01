"""Small models of beams. The beams start in the origin."""
import json

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA


def CreateBeam(element, length, variables, constitutive_law, sub_properties=(), number_of_elements=1, direction=(1.0, 0.0, 0.0), dynamic=False):
    """Model with a straight beam, fixed in the first node. The materials are read like the ones of the project files."""
    model = KM.Model()
    mp = model.CreateModelPart("Beam", 2)
    for variable in (KM.DISPLACEMENT, KM.REACTION, KM.ROTATION, KM.REACTION_MOMENT, KM.VOLUME_ACCELERATION, SMA.POINT_LOAD, SMA.POINT_MOMENT): mp.AddNodalSolutionStepVariable(variable)
    dimension = 2 if "2D" in element else 3
    mp.ProcessInfo[KM.DOMAIN_SIZE] = dimension
    nodes_per_element = int(element[-2])
    number_of_nodes = (nodes_per_element - 1) * number_of_elements + 1
    for i in range(number_of_nodes): mp.CreateNewNode(i + 1, *(length * i / (number_of_nodes - 1) * x for x in direction))
    material = {"properties" : [{"model_part_name" : "Beam", "properties_id" : 1,
        "Material" : {"constitutive_law" : constitutive_law, "Variables" : variables, "Tables" : {}},
        "sub_properties" : [{"properties_id" : i, "Material" : {"constitutive_law" : {"name" : law}, "Variables" : values, "Tables" : {}}} for i, law, values in sub_properties]}]}
    KM.ReadMaterialsUtility(model).ReadMaterials(KM.Parameters(json.dumps(material)))
    properties = mp.GetProperties()[1]
    for i in range(number_of_elements):
        first = i * (nodes_per_element - 1) + 1
        mp.CreateNewElement(element, i + 1, [first, first + 1] if nodes_per_element == 2 else [first, first + 2, first + 1], properties)
    translations, rotations = (("X", "Y"), ("Z",)) if dimension == 2 else (("X", "Y", "Z"), ("X", "Y", "Z"))
    for axes, variable, reaction in ((translations, "DISPLACEMENT_", "REACTION_"), (rotations, "ROTATION_", "REACTION_MOMENT_")):
        for axis in axes:
            KM.VariableUtils().AddDof(KM.KratosGlobals.GetVariable(variable + axis), KM.KratosGlobals.GetVariable(reaction + axis), mp)
            mp.GetNode(1).Fix(KM.KratosGlobals.GetVariable(variable + axis))
    last = mp.GetNode(number_of_nodes)
    if dimension == 2: # The condition of the moments needs all the degrees of freedom
        for variable, reaction in ((KM.DISPLACEMENT_Z, KM.REACTION_Z), (KM.ROTATION_X, KM.REACTION_MOMENT_X), (KM.ROTATION_Y, KM.REACTION_MOMENT_Y)):
            last.AddDof(variable, reaction)
            last.Fix(variable)
    mp.CreateNewCondition("PointLoadCondition{}D1N".format(dimension), 1, [last.Id], properties)
    mp.CreateNewCondition("PointMomentCondition3D1N", 2, [last.Id], properties)
    return model, mp, last


def CreateBeamStrategy(mp, maximum_iterations=30, tolerance=1.0e-9):
    criterion = KM.ResidualCriteria(tolerance, 1.0e-12)
    strategy = KM.ResidualBasedNewtonRaphsonStrategy(mp, KM.ResidualBasedIncrementalUpdateStaticScheme(), criterion, KM.ResidualBasedBlockBuilderAndSolver(KM.SkylineLUFactorizationSolver()),
                                                     maximum_iterations, True, False, True)
    strategy.SetEchoLevel(0)
    strategy.Initialize()
    strategy.Check()
    return strategy


def SolveStep(strategy, mp):
    """Returns if it converges"""
    mp.CloneTimeStep(mp.ProcessInfo[KM.TIME] + 1.0)
    mp.ProcessInfo[KM.STEP] += 1
    strategy.InitializeSolutionStep()
    strategy.Predict()
    converged = strategy.SolveSolutionStep()
    strategy.FinalizeSolutionStep()
    return converged
