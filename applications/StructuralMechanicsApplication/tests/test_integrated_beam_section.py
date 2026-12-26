import os
import tempfile
import shutil
import math

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis


def _write_rect_section_mdpa(base_path, b, h):
    hy = 0.5 * b
    hz = 0.5 * h
    content = f"""Begin ModelPartData
End ModelPartData

Begin Properties 0
End Properties

Begin Nodes
  1 {-hy} {-hz} 0.0
  2 {hy} {-hz} 0.0
  3 {hy} {hz} 0.0
  4 {-hy} {hz} 0.0
End Nodes

Begin Elements Element2D4N
  1 0 1 2 3 4
End Elements
"""
    with open(base_path + ".mdpa", "w") as f:
        f.write(content)


def _write_composite_section_mdpa(base_path):
    # SteelGirder: y in [-0.1, 0.1], z in [-0.2, 0.0] (A = 0.04, z_c = -0.1)
    # ConcreteDeck: y in [-0.3, 0.3], z in [0.0, 0.2] (A = 0.12, z_c = +0.1)
    content = """Begin ModelPartData
End ModelPartData

Begin Properties 0
End Properties

Begin Nodes
  1 -0.1 -0.2 0.0
  2  0.1 -0.2 0.0
  3  0.1  0.0 0.0
  4 -0.1  0.0 0.0
  5 -0.3  0.0 0.0
  6  0.3  0.0 0.0
  7  0.3  0.2 0.0
  8 -0.3  0.2 0.0
End Nodes

Begin Elements Element2D4N
  1 0 1 2 3 4
  2 0 5 6 7 8
End Elements

Begin SubModelPart SteelGirder
  Begin SubModelPartNodes
    1
    2
    3
    4
  End SubModelPartNodes
  Begin SubModelPartElements
    1
  End SubModelPartElements
End SubModelPart

Begin SubModelPart ConcreteDeck
  Begin SubModelPartNodes
    5
    6
    7
    8
  End SubModelPartNodes
  Begin SubModelPartElements
    2
  End SubModelPartElements
End SubModelPart
"""
    with open(base_path + ".mdpa", "w") as f:
        f.write(content)


class TestIntegratedBeamSection(KratosUnittest.TestCase):

    def setUp(self):
        self.tmp_dir = tempfile.mkdtemp(prefix="kratos_beam_sec_")
        SMA.BeamCrossSection.ClearCache()

    def tearDown(self):
        SMA.BeamCrossSection.ClearCache()
        shutil.rmtree(self.tmp_dir, ignore_errors=True)

    def _write_cantilever_mdpa(self, base_path, elem_name, length=4.0, n_elems=4, dim=3):
        lines = ["Begin ModelPartData", "End ModelPartData", "", "Begin Properties 1", "End Properties", "", "Begin Nodes"]
        for i in range(n_elems + 1):
            x = length * i / n_elems
            lines.append(f"  {i + 1} {x} 0.0 0.0")
        lines += ["End Nodes", "", f"Begin Elements {elem_name}"]
        for i in range(n_elems):
            lines.append(f"  {i + 1} 1 {i + 1} {i + 2}")
        lines += ["End Elements", ""]
        cond_name = "PointLoadCondition3D1N" if dim == 3 else "PointLoadCondition2D1N"
        lines += [f"Begin Conditions {cond_name}", f"  1 1 {n_elems + 1}", "End Conditions", ""]
        lines += ["Begin SubModelPart BeamPart", "  Begin SubModelPartNodes"]
        for i in range(n_elems + 1):
            lines.append(f"    {i + 1}")
        lines += ["  End SubModelPartNodes", "  Begin SubModelPartElements"]
        for i in range(n_elems):
            lines.append(f"    {i + 1}")
        lines += ["  End SubModelPartElements", "End SubModelPart", ""]
        lines += ["Begin SubModelPart FixedEnd", "  Begin SubModelPartNodes", "    1", "  End SubModelPartNodes", "End SubModelPart", ""]
        lines += ["Begin SubModelPart FreeEnd", "  Begin SubModelPartNodes", f"    {n_elems + 1}", "  End SubModelPartNodes"]
        lines += ["  Begin SubModelPartConditions", "    1", "  End SubModelPartConditions", "End SubModelPart", ""]
        with open(base_path + ".mdpa", "w") as f:
            f.write("\n".join(lines))

    def test_3d_cantilever_homogeneous_and_extrusion(self):
        sec_path = os.path.join(self.tmp_dir, "rect_section")
        beam_path = os.path.join(self.tmp_dir, "cantilever_3d")
        mat_path = os.path.join(self.tmp_dir, "materials_3d.json")

        b, h, L = 0.2, 0.4, 4.0
        E, nu = 200.0e9, 0.3
        G = E / (2.0 * (1.0 + nu))
        A = b * h
        Iz = h * b**3 / 12.0
        P_y = -10000.0
        P_x = 50000.0

        _write_rect_section_mdpa(sec_path, b, h)
        self._write_cantilever_mdpa(beam_path, "LinearTimoshenkoBeamElement3D2N", length=L, n_elems=4, dim=3)

        mat_json = KM.Parameters(f"""{{
            "properties": [{{
                "model_part_name": "Structure.BeamPart",
                "properties_id": 1,
                "Material": {{
                    "constitutive_law": {{ "name": "Integrated3DBeamConstitutiveLaw" }},
                    "Variables": {{
                        "BEAM_SECTION_MESH_FILE": "{sec_path}",
                        "BEAM_SECTION_INTEGRATION_ORDER": 2
                    }}
                }},
                "sub_properties": [{{
                    "properties_id": 11,
                    "Material": {{
                        "constitutive_law": {{ "name": "LinearElastic3DLaw" }},
                        "Variables": {{
                            "YOUNG_MODULUS": {E},
                            "POISSON_RATIO": {nu},
                            "DENSITY": 7850.0
                        }}
                    }}
                }}]
            }}]
        }}""")
        with open(mat_path, "w") as f:
            f.write(mat_json.PrettyPrintJsonString())

        params = KM.Parameters(f"""{{
            "problem_data": {{
                "problem_name": "cantilever_3d",
                "parallel_type": "OpenMP",
                "echo_level": 0,
                "start_time": 0.0,
                "end_time": 1.0
            }},
            "solver_settings": {{
                "solver_type": "Static",
                "model_part_name": "Structure",
                "domain_size": 3,
                "echo_level": 0,
                "analysis_type": "linear",
                "model_import_settings": {{
                    "input_type": "mdpa",
                    "input_filename": "{beam_path}"
                }},
                "material_import_settings": {{
                    "materials_filename": "{mat_path}"
                }},
                "time_stepping": {{ "time_step": 1.0 }},
                "rotation_dofs": true,
                "line_search": false,
                "convergence_criterion": "residual_criterion",
                "displacement_relative_tolerance": 1e-8,
                "displacement_absolute_tolerance": 1e-10,
                "residual_relative_tolerance": 1e-8,
                "residual_absolute_tolerance": 1e-10,
                "max_iteration": 10
            }},
            "processes": {{
                "constraints_process_list": [{{
                    "python_module": "assign_vector_variable_process",
                    "kratos_module": "KratosMultiphysics",
                    "Parameters": {{
                        "model_part_name": "Structure.FixedEnd",
                        "variable_name": "DISPLACEMENT",
                        "constrained": [true, true, true],
                        "value": [0.0, 0.0, 0.0]
                    }}
                }}, {{
                    "python_module": "assign_vector_variable_process",
                    "kratos_module": "KratosMultiphysics",
                    "Parameters": {{
                        "model_part_name": "Structure.FixedEnd",
                        "variable_name": "ROTATION",
                        "constrained": [true, true, true],
                        "value": [0.0, 0.0, 0.0]
                    }}
                }}],
                "loads_process_list": [{{
                    "python_module": "assign_vector_by_direction_to_condition_process",
                    "kratos_module": "KratosMultiphysics",
                    "Parameters": {{
                        "model_part_name": "Structure.FreeEnd",
                        "variable_name": "POINT_LOAD",
                        "modulus": {math.hypot(P_x, P_y)},
                        "direction": [{P_x}, {P_y}, 0.0]
                    }}
                }}],
                "list_other_processes": [{{
                    "python_module": "extrude_beam_section_process",
                    "kratos_module": "KratosMultiphysics.StructuralMechanicsApplication",
                    "Parameters": {{
                        "beam_model_part_name": "Structure.BeamPart",
                        "extruded_model_part_name": "ExtrudedBeam",
                        "subdivisions_per_element": 2
                    }}
                }}]
            }}
        }}""")

        model = KM.Model()
        sim = StructuralMechanicsAnalysis(model, params)
        sim.Run()

        tip_node = model["Structure"].GetNode(5)
        u_x = tip_node.GetSolutionStepValue(KM.DISPLACEMENT_X)
        u_y = tip_node.GetSolutionStepValue(KM.DISPLACEMENT_Y)

        expected_ux = P_x * L / (E * A)
        expected_uy = P_y * L**3 / (3.0 * E * Iz) + P_y * L / (G * A)

        self.assertAlmostEqual(u_x, expected_ux, delta=1e-4 * abs(expected_ux))
        self.assertAlmostEqual(u_y, expected_uy, delta=1e-3 * abs(expected_uy))

        # Verify extruded 3D model part
        ext_mp = model["ExtrudedBeam"]
        # 4 beam elements * 2 subdivisions * 1 quad section element = 8 Hexahedra3D8
        self.assertEqual(ext_mp.NumberOfElements(), 8)
        # 4 beam elements * (2 + 1) slices * 4 section nodes = 48 nodes
        self.assertEqual(ext_mp.NumberOfNodes(), 48)

        # Verify extruded 3D stresses, strains, invariants, generalized forces, local axes, and nodal projections
        ext_elem = ext_mp.GetElement(1)
        first_elem_stress = ext_elem.GetValue(KM.CAUCHY_STRESS_VECTOR)
        first_elem_strain = ext_elem.GetValue(KM.GREEN_LAGRANGE_STRAIN_VECTOR)
        first_elem_principals = ext_elem.GetValue(SMA.PRINCIPAL_CAUCHY_STRESS_VECTOR)
        self.assertEqual(len(first_elem_stress), 6)
        self.assertEqual(len(first_elem_strain), 6)
        self.assertEqual(len(first_elem_principals), 3)
        self.assertAlmostEqual(first_elem_stress[0], P_x / A, delta=1e-2 * abs(P_x / A))
        self.assertGreaterEqual(first_elem_principals[0], first_elem_principals[1])
        self.assertGreaterEqual(first_elem_principals[1], first_elem_principals[2])
        self.assertGreater(ext_elem.GetValue(SMA.VON_MISES_STRESS), 0.0)
        self.assertAlmostEqual(ext_elem.GetValue(SMA.AXIAL_FORCE), P_x, delta=1e-2 * abs(P_x))
        self.assertAlmostEqual(ext_elem.GetValue(SMA.SHEAR_FORCE_Y), P_y, delta=1e-2 * abs(P_y))
        self.assertAlmostEqual(ext_elem.GetValue(KM.LOCAL_AXIS_1)[0], 1.0, places=6)

        # Verify nodal projection (VON_MISES_STRESS & CAUCHY_STRESS_VECTOR on extruded nodes)
        ext_node = ext_mp.GetNode(1)
        self.assertGreater(ext_node.GetValue(SMA.VON_MISES_STRESS), 0.0)
        self.assertEqual(len(ext_node.GetValue(KM.CAUCHY_STRESS_VECTOR)), 6)

        # Verify VtkOutputProcess writes a valid VTU file from the extruded 3D ModelPart
        vtk_dir = os.path.join(self.tmp_dir, "vtk_out")
        vtk_params = KM.Parameters(f"""{{
            "model_part_name": "ExtrudedBeam",
            "output_path": "{vtk_dir}",
            "file_format": "ascii",
            "nodal_solution_step_data_variables": ["DISPLACEMENT", "ROTATION"],
            "nodal_data_value_variables": ["VON_MISES_STRESS", "CAUCHY_STRESS_VECTOR"],
            "element_data_value_variables": [
                "CAUCHY_STRESS_VECTOR",
                "GREEN_LAGRANGE_STRAIN_VECTOR",
                "PRINCIPAL_CAUCHY_STRESS_VECTOR",
                "VON_MISES_STRESS",
                "AXIAL_FORCE",
                "BENDING_MOMENT_Z",
                "SHEAR_FORCE_Y"
            ]
        }}""")
        vtk_io = KM.VtkOutput(ext_mp, vtk_params)
        vtk_io.PrintOutput()
        self.assertTrue(any(fn.endswith(".vtk") for fn in os.listdir(vtk_dir)))

    def test_2d_composite_beam_and_extrusion_submodelparts(self):
        sec_path = os.path.join(self.tmp_dir, "comp_section")
        beam_path = os.path.join(self.tmp_dir, "cantilever_2d")
        mat_path = os.path.join(self.tmp_dir, "materials_2d.json")

        L = 3.0
        P_x = 100000.0
        _write_composite_section_mdpa(sec_path)
        self._write_cantilever_mdpa(beam_path, "LinearTimoshenkoBeamElement2D2N", length=L, n_elems=3, dim=2)

        mat_json = KM.Parameters(f"""{{
            "properties": [{{
                "model_part_name": "Structure.BeamPart",
                "properties_id": 1,
                "Material": {{
                    "constitutive_law": {{ "name": "Integrated2DBeamConstitutiveLaw" }},
                    "Variables": {{
                        "BEAM_SECTION_MESH_FILE": "{sec_path}",
                        "BEAM_SECTION_INTEGRATION_ORDER": 2
                    }}
                }},
                "sub_properties": [{{
                    "properties_id": 11,
                    "Material": {{
                        "constitutive_law": {{ "name": "LinearElastic3DLaw" }},
                        "Variables": {{
                            "IDENTIFIER": "SteelGirder",
                            "YOUNG_MODULUS": 210.0e9,
                            "POISSON_RATIO": 0.3,
                            "DENSITY": 7850.0
                        }}
                    }}
                }}, {{
                    "properties_id": 12,
                    "Material": {{
                        "constitutive_law": {{ "name": "LinearElastic3DLaw" }},
                        "Variables": {{
                            "IDENTIFIER": "ConcreteDeck",
                            "YOUNG_MODULUS": 30.0e9,
                            "POISSON_RATIO": 0.2,
                            "DENSITY": 2500.0
                        }}
                    }}
                }}]
            }}]
        }}""")
        with open(mat_path, "w") as f:
            f.write(mat_json.PrettyPrintJsonString())

        params = KM.Parameters(f"""{{
            "problem_data": {{
                "problem_name": "cantilever_2d",
                "parallel_type": "OpenMP",
                "echo_level": 0,
                "start_time": 0.0,
                "end_time": 1.0
            }},
            "solver_settings": {{
                "solver_type": "Static",
                "model_part_name": "Structure",
                "domain_size": 2,
                "echo_level": 0,
                "analysis_type": "linear",
                "model_import_settings": {{
                    "input_type": "mdpa",
                    "input_filename": "{beam_path}"
                }},
                "material_import_settings": {{
                    "materials_filename": "{mat_path}"
                }},
                "time_stepping": {{ "time_step": 1.0 }},
                "rotation_dofs": true,
                "line_search": false,
                "convergence_criterion": "residual_criterion",
                "displacement_relative_tolerance": 1e-8,
                "displacement_absolute_tolerance": 1e-10,
                "residual_relative_tolerance": 1e-8,
                "residual_absolute_tolerance": 1e-10,
                "max_iteration": 10
            }},
            "processes": {{
                "constraints_process_list": [{{
                    "python_module": "assign_vector_variable_process",
                    "kratos_module": "KratosMultiphysics",
                    "Parameters": {{
                        "model_part_name": "Structure.FixedEnd",
                        "variable_name": "DISPLACEMENT",
                        "constrained": [true, true, false],
                        "value": [0.0, 0.0, 0.0]
                    }}
                }}, {{
                    "python_module": "assign_scalar_variable_process",
                    "kratos_module": "KratosMultiphysics",
                    "Parameters": {{
                        "model_part_name": "Structure.FixedEnd",
                        "variable_name": "ROTATION_Z",
                        "constrained": true,
                        "value": 0.0
                    }}
                }}],
                "loads_process_list": [{{
                    "python_module": "assign_vector_by_direction_to_condition_process",
                    "kratos_module": "KratosMultiphysics",
                    "Parameters": {{
                        "model_part_name": "Structure.FreeEnd",
                        "variable_name": "POINT_LOAD",
                        "modulus": {P_x},
                        "direction": [1.0, 0.0, 0.0]
                    }}
                }}],
                "list_other_processes": [{{
                    "python_module": "extrude_beam_section_process",
                    "kratos_module": "KratosMultiphysics.StructuralMechanicsApplication",
                    "Parameters": {{
                        "beam_model_part_name": "Structure.BeamPart",
                        "extruded_model_part_name": "ExtrudedCompositeBeam",
                        "subdivisions_per_element": 1
                    }}
                }}]
            }}
        }}""")

        model = KM.Model()
        sim = StructuralMechanicsAnalysis(model, params)
        sim.Run()

        EA_expected = 210.0e9 * 0.04 + 30.0e9 * 0.12
        tip_ux = model["Structure"].GetNode(4).GetSolutionStepValue(KM.DISPLACEMENT_X)
        self.assertAlmostEqual(tip_ux, P_x * L / EA_expected, delta=1e-4 * (P_x * L / EA_expected))

        ext_mp = model["ExtrudedCompositeBeam"]
        self.assertTrue(ext_mp.HasSubModelPart("SteelGirder"))
        self.assertTrue(ext_mp.HasSubModelPart("ConcreteDeck"))
        self.assertEqual(ext_mp.GetSubModelPart("SteelGirder").NumberOfElements(), 3)
        self.assertEqual(ext_mp.GetSubModelPart("ConcreteDeck").NumberOfElements(), 3)


if __name__ == "__main__":
    KratosUnittest.main()
