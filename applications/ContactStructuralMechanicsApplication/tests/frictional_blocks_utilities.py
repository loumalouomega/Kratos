import json

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.ContactStructuralMechanicsApplication as CSMA
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis

def WriteBlocks(file_name, blocks, pairs, axisymmetric=False):
    """ Writes the mdpa of several rectangular blocks of quadrilaterals

    Keyword arguments:
    file_name -- The name of the file, without extension
    blocks -- Dictionary with the coordinates of the lines of nodes of each block (name : (xs, ys)), or a function (i, j) -> (x, y)
              with the numbers of divisions (name : (nx, ny, function))
    pairs -- List of pairs of sub model parts of the contact, as ("upper_bottom", "base_top")
    """
    nodes, elements, parts = [], [], {}
    for name, block in blocks.items():
        if len(block) == 2:
            xs, ys = block
            nx, ny, position = len(xs) - 1, len(ys) - 1, lambda i, j, xs=xs, ys=ys : (xs[i], ys[j])
        else:
            nx, ny, position = block
        first = len(nodes) + 1
        index = lambda i, j : first + i + (nx + 1) * j
        for j in range(ny + 1):
            for i in range(nx + 1):
                nodes.append(position(i, j))
        ids = []
        for j in range(ny):
            for i in range(nx):
                elements.append((index(i, j), index(i + 1, j), index(i + 1, j + 1), index(i, j + 1)))
                ids.append(len(elements))
        parts[name] = (range(first, len(nodes) + 1), ids)
        parts[name + "_bottom"] = ([index(i, 0) for i in range(nx + 1)], [])
        parts[name + "_top"] = ([index(i, ny) for i in range(nx + 1)], [])
    for i, pair in enumerate(pairs):
        parts["contact_" + str(i)] = (sorted({node for part in pair for node in parts[part][0]}), [])

    with open(file_name + ".mdpa", "w") as file:
        file.write("Begin ModelPartData\nEnd ModelPartData\n\nBegin Properties 0\nEnd Properties\n\nBegin Nodes\n")
        file.writelines("{} {!r} {!r} 0.0\n".format(i + 1, float(x), float(y)) for i, (x, y) in enumerate(nodes))
        file.write("End Nodes\n\nBegin Elements " + ("Axisym" if axisymmetric else "") + "SmallDisplacementElement2D4N\n")
        file.writelines("{} 0 {} {} {} {}\n".format(i + 1, *element) for i, element in enumerate(elements))
        file.write("End Elements\n\n")
        for name, (node_ids, element_ids) in parts.items():
            file.write("Begin SubModelPart " + name + "\nBegin SubModelPartNodes\n" + "\n".join(map(str, node_ids)))
            file.write("\nEnd SubModelPartNodes\nBegin SubModelPartElements\n" + "\n".join(map(str, element_ids)))
            file.write("\nEnd SubModelPartElements\nEnd SubModelPart\n\n")

def CreateParameters(file_name, blocks, pairs, mortar_type, laws, end_time, time_step, young_modulus=1.0e3, solver_settings=None, contact_settings=None, axisymmetric=False):
    """ Writes the mesh and the materials and returns the project parameters of a frictional problem

    Keyword arguments:
    laws -- List with the friction coefficient (Coulomb) or the settings of the law of each pair
    solver_settings, contact_settings -- Additional settings of the solver and of the contact process
    """
    WriteBlocks(file_name, blocks, pairs, axisymmetric)

    materials = {"properties" : []}
    for i, name in enumerate(blocks):
        modulus = young_modulus[name] if isinstance(young_modulus, dict) else young_modulus
        materials["properties"].append({
            "model_part_name" : "Structure." + name, "properties_id" : i + 1,
            "Material" : {"constitutive_law" : {"name" : "LinearElasticAxisym2DLaw" if axisymmetric else "LinearElasticPlaneStrain2DLaw"},
                "Variables" : {"YOUNG_MODULUS" : modulus, "DENSITY" : 1.0, "POISSON_RATIO" : 0.3, "THICKNESS" : 1.0}, "Tables" : {}}})
    with open(file_name + "_materials.json", "w") as file:
        json.dump(materials, file)

    settings = {
        "model_part_name" : "Structure", "domain_size" : 2, "solver_type" : "Static", "echo_level" : 0, "analysis_type" : "non_linear",
        "model_import_settings" : {"input_type" : "mdpa", "input_filename" : file_name},
        "material_import_settings" : {"materials_filename" : file_name + "_materials.json"},
        "contact_settings" : {"mortar_type" : mortar_type},
        "time_stepping" : {"time_step" : time_step},
        "convergence_criterion" : "contact_residual_criterion",
        "displacement_relative_tolerance" : 1.0e-8, "displacement_absolute_tolerance" : 1.0e-12,
        "residual_relative_tolerance" : 1.0e-8, "residual_absolute_tolerance" : 1.0e-10,
        "max_iteration" : 30, "buffer_size" : 3,
        "linear_solver_settings" : {"solver_type" : "skyline_lu_factorization"}}
    settings.update(solver_settings or {})

    # The MPC contact has its own settings in the solver
    is_mpc = mortar_type == "MPCContactFrictional"
    if is_mpc:
        settings.pop("contact_settings")
        settings["mpc_contact_settings"] = {"contact_type" : "Frictional"}
        settings["convergence_criterion"] = "residual_criterion"
        settings["clear_storage"] = settings["reform_dofs_at_each_step"] = True

    # The contact of Nitsche is for the solver without contact
    if mortar_type == "Nitsche":
        settings.pop("contact_settings")
        settings["convergence_criterion"] = "residual_criterion"
        settings["reform_dofs_at_each_step"] = True
        processes = [{"python_module" : "nitsche_contact_process", "kratos_module" : "KratosMultiphysics.ContactStructuralMechanicsApplication", "Parameters" : {"slave_model_part_name" : "Structure." + pair[0],
            "master_model_part_name" : "Structure." + pair[1], "friction_coefficient" : law, **(contact_settings or {})}} for pair, law in zip(pairs, laws)]
        return KM.Parameters(json.dumps({
            "problem_data" : {"problem_name" : "frictional_blocks", "parallel_type" : "OpenMP", "start_time" : 0.0, "end_time" : end_time, "echo_level" : 0},
            "solver_settings" : settings, "processes" : {"contact_process_list" : processes}, "output_processes" : {}}))

    process_settings = {
        "model_part_name" : "Structure",
        "assume_master_slave" : {str(i) : [pair[0]] for i, pair in enumerate(pairs)},
        "contact_model_part" : {str(i) : ["contact_" + str(i)] for i in range(len(pairs))},
        "friction_coefficients" : {str(i) : law for i, law in enumerate(laws) if not isinstance(law, dict)},
        "frictional_laws" : [dict(law, pair=str(i)) for i, law in enumerate(laws) if isinstance(law, dict)],
        "contact_type" : "Frictional"}
    if axisymmetric:
        process_settings["alternative_formulations"] = {"axisymmetric" : True}
    process_settings.update(contact_settings or {})
    if is_mpc:
        module = "mpc_contact_process"
    elif mortar_type.startswith("ALM"):
        module = "alm_contact_process"
    else:
        module = "explicit_penalty_contact_process" if settings.get("time_integration_method") == "explicit" else "penalty_contact_process"
    return KM.Parameters(json.dumps({
        "problem_data" : {"problem_name" : "frictional_blocks", "parallel_type" : "OpenMP", "start_time" : 0.0, "end_time" : end_time, "echo_level" : 0},
        "solver_settings" : settings,
        "processes" : {"contact_process_list" : [{
            "python_module" : module, "kratos_module" : "KratosMultiphysics.ContactStructuralMechanicsApplication", "Parameters" : process_settings}]},
        "output_processes" : {}}))

class FrictionalBlocksAnalysis(StructuralMechanicsAnalysis):
    """ Analysis with the boundary conditions given by functions

    Keyword arguments:
    conditions -- Function (model_part, time), called at the beginning of each step
    output -- Function (model_part, time), called at the end of each step
    """
    def __init__(self, model, parameters, conditions, output):
        self.conditions = conditions
        self.output = output
        self.all_converged = True
        self.iterations = []
        super().__init__(model, parameters)

    def ApplyBoundaryConditions(self):
        super().ApplyBoundaryConditions()
        self.conditions(self._GetSolver().GetComputingModelPart().GetRootModelPart(), self.time)

    def FinalizeSolutionStep(self):
        model_part = self._GetSolver().GetComputingModelPart().GetRootModelPart()
        self.iterations.append(model_part.ProcessInfo[KM.NL_ITERATION_NUMBER])
        # NOTE: IsConverged() of the strategy updates the contact state again, so it is not called here
        self.all_converged = self.all_converged and self.iterations[-1] < self.project_parameters["solver_settings"]["max_iteration"].GetInt()
        super().FinalizeSolutionStep()
        self.output(model_part, self.time)

def FixDisplacement(nodes, x=None, y=None):
    for node in nodes:
        for variable, value in ((KM.DISPLACEMENT_X, x), (KM.DISPLACEMENT_Y, y)):
            if value is not None:
                node.Fix(variable)
                node.SetSolutionStepValue(variable, value)
        node.Fix(KM.DISPLACEMENT_Z)

def TotalReaction(nodes):
    return [sum(node.GetSolutionStepValue(KM.REACTION)[i] for node in nodes) for i in range(2)]
