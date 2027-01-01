import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis

# The nodes of each element, as positions in a lattice with three nodes per side of the cell (the nodes of the linear elements are the corners)
_QUADRILATERAL = [(0,0), (2,0), (2,2), (0,2), (1,0), (2,1), (1,2), (0,1), (1,1)]
_HEXAHEDRON = [(0,0,0), (2,0,0), (2,2,0), (0,2,0), (0,0,2), (2,0,2), (2,2,2), (0,2,2),
               (1,0,0), (2,1,0), (1,2,0), (0,1,0), (0,0,1), (2,0,1), (2,2,1), (0,2,1), (1,0,2), (2,1,2), (1,2,2), (0,1,2),
               (1,1,0), (1,0,1), (2,1,1), (1,2,1), (0,1,1), (1,1,2), (1,1,1)]

def _simplex(corners):
    """ The nodes of a quadratic simplex from its corners """
    edges = [(0,1), (1,2), (2,0), (0,3), (1,3), (2,3)] if len(corners) == 4 else [(0,1), (1,2), (2,0)]
    return corners + [tuple((a + b)//2 for a, b in zip(corners[i], corners[j])) for i, j in edges]

_TRIANGLES = [_simplex([(0,0), (2,0), (2,2)]), _simplex([(0,0), (2,2), (0,2)])]
_TETRAHEDRA = [_simplex([(0,0,0)] + pair + [(2,2,2)]) for pair in (
    [(2,0,0), (2,2,0)], [(2,2,0), (0,2,0)], [(0,2,0), (0,2,2)], [(0,2,2), (0,0,2)], [(0,0,2), (2,0,2)], [(2,0,2), (2,0,0)])]

_PRISM = lambda t: [n + (z,) for z in (0, 2) for n in t[:3]] + [n + (0,) for n in t[3:]] + [n + (1,) for n in t[:3]] + [n + (2,) for n in t[3:]]
_PRISMS = [_PRISM(triangle) for triangle in _TRIANGLES]

# Name of the element: (elements of the cell, number of nodes)
ELEMENTS = {
    "2D3N"  : (_TRIANGLES, 3), "2D6N" : (_TRIANGLES, 6), "2D4N" : ([_QUADRILATERAL], 4), "2D8N" : ([_QUADRILATERAL], 8), "2D9N" : ([_QUADRILATERAL], 9),
    "3D6N"  : (_PRISMS, 6), "3D15N" : (_PRISMS, 15), "3D4N" : (_TETRAHEDRA, 4), "3D10N" : (_TETRAHEDRA, 10), "3D8N" : ([_HEXAHEDRON], 8), "3D20N" : ([_HEXAHEDRON], 20), "3D27N" : ([_HEXAHEDRON], 27)}

def create_block(model_part, element_type, divisions, origin, mapping, properties, element_name = "SmallDisplacementElement", straight_sides = True):
    """ Creates a structured mesh. The nodes are placed on mapping(xi), with xi in the unit square or cube.
    Returns the nodes as a dictionary, with their position on the lattice as key. The last direction is the normal to the interface

    Keyword arguments:
    origin -- The number of nodes and elements already in the model part
    straight_sides -- If false all the nodes are placed on the mapping, so the sides are curved
    """
    dimension = len(divisions)
    elements, number_of_nodes = ELEMENTS[element_type]
    nodes = {}
    node_id, element_id = origin
    ranges = [range(n) for n in divisions]
    cells = [()]
    for r in ranges:
        cells = [c + (i,) for c in cells for i in r]

    # With straight sides the mid nodes are the average of the corners. The edges of the simplices always go from the lowest to the highest corner
    is_simplex = elements not in ([_QUADRILATERAL], [_HEXAHEDRON])
    def position(key):
        if not straight_sides:
            return mapping([k/(2.0*n) for k, n in zip(key, divisions)])
        corners = [()]
        for k in key:
            corners = [c + (v,) for c in corners for v in ((k,) if k%2 == 0 else (k - 1, k + 1))]
        if is_simplex:
            corners = [corners[0], corners[-1]]
        points = [mapping([k/(2.0*n) for k, n in zip(corner, divisions)]) for corner in corners]
        return [sum(p[i] for p in points)/len(points) for i in range(dimension)]

    for cell in cells:
        for element in elements:
            ids = []
            for local in element[:number_of_nodes]:
                key = tuple(2*c + l for c, l in zip(cell, local))
                if key not in nodes:
                    node_id += 1
                    x = position(key)
                    nodes[key] = model_part.CreateNewNode(node_id, x[0], x[1], x[2] if dimension == 3 else 0.0)
                ids.append(nodes[key].Id)
            element_id += 1
            model_part.CreateNewElement(element_name + element_type, element_id, ids, properties)
    return nodes, (node_id, element_id)

def create_interface_conditions(model_part, element_type, nodes, divisions, level, is_bottom, properties):
    """ Creates the linear conditions of a face of a 3D block of create_block, with the normal pointing outwards

    Keyword arguments:
    level -- The position of the face on the lattice, in the last direction
    is_bottom -- If it is the lower face
    """
    facets = [_QUADRILATERAL[:4]] if ELEMENTS[element_type][0] == [_HEXAHEDRON] else [triangle[:3] for triangle in _TRIANGLES]
    condition_id = model_part.GetRootModelPart().NumberOfConditions()
    for i in range(divisions[0]):
        for j in range(divisions[1]):
            for facet in facets:
                condition_id += 1
                ids = [nodes[(2*i + a, 2*j + b, level)].Id for a, b in (reversed(facet) if is_bottom else facet)]
                model_part.CreateNewCondition("SurfaceCondition3D" + str(len(ids)) + "N", condition_id, ids, properties)

def create_analysis(model, dimension, mortar_type, process_name, process_parameters, solver_parameters = "{}"):
    """ Creates the analysis of a model that is not read from a file. The model part must be filled before running it """
    process = KM.Parameters("""{
        "python_module" : "",
        "kratos_module" : "KratosMultiphysics.ContactStructuralMechanicsApplication"
    }""")
    process["python_module"].SetString(process_name)
    process.AddValue("Parameters", process_parameters)
    # NOTE: The contact criteria compare the square of the norms
    parameters = KM.Parameters("""{
        "problem_data" : {"problem_name" : "quadratic_mortar", "parallel_type" : "OpenMP", "start_time" : 0.0, "end_time" : 1.0, "echo_level" : 0},
        "solver_settings" : {
            "model_part_name"                 : "Structure",
            "domain_size"                     : 3,
            "solver_type"                     : "Static",
            "echo_level"                      : 0,
            "analysis_type"                   : "non_linear",
            "model_import_settings"           : {"input_type" : "use_input_model_part"},
            "material_import_settings"        : {"materials_filename" : ""},
            "contact_settings"                : {"mortar_type" : "", "contact_residual_relative_tolerance" : 1.0e-20, "contact_residual_absolute_tolerance" : 1.0e-20,
                "frictional_stick_contact_residual_relative_tolerance" : 1.0e-20, "frictional_stick_contact_residual_absolute_tolerance" : 1.0e-20,
                "frictional_slip_contact_residual_relative_tolerance"  : 1.0e-20, "frictional_slip_contact_residual_absolute_tolerance"  : 1.0e-20},
            "time_stepping"                   : {"time_step" : 1.0},
            "convergence_criterion"           : "contact_residual_criterion",
            "displacement_relative_tolerance" : 1.0e-12,
            "displacement_absolute_tolerance" : 1.0e-14,
            "residual_relative_tolerance"     : 1.0e-24,
            "residual_absolute_tolerance"     : 1.0e-20,
            "max_iteration"                   : 15
        },
        "processes" : {"contact_process_list" : []}
    }""")
    parameters["solver_settings"]["domain_size"].SetInt(dimension)
    parameters["solver_settings"]["contact_settings"]["mortar_type"].SetString(mortar_type)
    solver_settings = KM.Parameters(solver_parameters) # These have priority
    solver_settings.RecursivelyAddMissingParameters(parameters["solver_settings"])
    parameters["solver_settings"] = solver_settings
    parameters["processes"]["contact_process_list"].Append(process)
    return StructuralMechanicsAnalysis(model, parameters)

def create_elastic_properties(model_part, young_modulus, poisson_ratio):
    dimension = model_part.ProcessInfo[KM.DOMAIN_SIZE]
    properties = model_part.CreateNewProperties(1)
    properties.SetValue(KM.YOUNG_MODULUS, young_modulus)
    properties.SetValue(KM.POISSON_RATIO, poisson_ratio)
    properties.SetValue(KM.THICKNESS, 1.0)
    law = SMA.LinearElastic3DLaw() if dimension == 3 else SMA.LinearElasticPlaneStress2DLaw()
    properties.SetValue(KM.CONSTITUTIVE_LAW, law)
    return properties
