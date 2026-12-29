import json
import os
import shutil
import subprocess
import tempfile
from pathlib import Path
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.SandboxApplication as Sandbox
import KratosMultiphysics.KratosUnittest as KratosUnittest

from KratosMultiphysics.SandboxApplication.forms import SandboxForm
from KratosMultiphysics.SandboxApplication.sympy_backend import SymPyFormSpec


def _has_fenicsx():
    try:
        import basix.ufl  # noqa: F401
        import ffcx  # noqa: F401
        import ufl  # noqa: F401
        return True
    except ImportError:
        return False


def _has_sympy():
    try:
        import sympy  # noqa: F401
        return True
    except ImportError:
        return False


def _find_kratos_build_paths():
    """Locate Kratos source root and libKratosCore.so directory for standalone C++ compile tests."""
    kratos_root = Path(__file__).resolve().parents[3]
    kratos_inc = kratos_root / "kratos"
    ext_inc = kratos_root / "external_libraries"
    lib_dir = None
    for cand in (
        kratos_root / "bin" / "Release" / "libs",
        kratos_root / "bin" / "Debug" / "libs",
        kratos_root / "bin" / "RelWithDebInfo" / "libs",
    ):
        if (cand / "libKratosCore.so").is_file():
            lib_dir = cand
            break
    cxx = shutil.which("g++") or shutil.which("clang++")
    if not (cxx and kratos_inc.is_dir() and ext_inc.is_dir() and lib_dir is not None):
        return None
    return cxx, kratos_inc, ext_inc, lib_dir


def _compile_and_run_standalone(
    tmp_dir: Path,
    cpp_files,
    harness_code: str,
) -> dict:
    """Compile exported C++ files + harness with ZERO SandboxApplication / ufcx.h include paths."""
    env_info = _find_kratos_build_paths()
    if env_info is None:
        return {}
    cxx, kratos_inc, ext_inc, lib_dir = env_info

    harness_path = tmp_dir / "harness.cpp"
    harness_path.write_text(harness_code, encoding="utf-8")
    exe_path = tmp_dir / "run_exported"

    cmd = [
        cxx,
        "-std=c++20",
        "-O0",
        "-Wall",
        "-Wsuggest-override",
        "-DBOOST_UBLAS_MOVE_SEMANTICS",
        "-DEIGEN_MPL2_ONLY",
        f"-I{kratos_inc}",
        "-isystem", str(ext_inc),
    ]
    if Path("/usr/include/eigen3").is_dir():
        cmd.extend(["-isystem", "/usr/include/eigen3"])
    cmd.extend([
        f"-I{tmp_dir}",
        *[str(p) for p in cpp_files],
        str(harness_path),
        f"-L{lib_dir}",
        "-lKratosCore",
        f"-Wl,-rpath,{lib_dir}",
        "-o", str(exe_path),
    ])

    comp = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if comp.returncode != 0:
        raise AssertionError(
            f"Standalone C++ compilation failed!\nCommand: {' '.join(cmd)}\n"
            f"stdout:\n{comp.stdout}\nstderr:\n{comp.stderr}"
        )

    run_env = os.environ.copy()
    run_env["LD_LIBRARY_PATH"] = f"{lib_dir}:{run_env.get('LD_LIBRARY_PATH', '')}"
    proc = subprocess.run(
        [str(exe_path)], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, env=run_env
    )
    if proc.returncode != 0:
        raise AssertionError(
            f"Standalone exported executable failed (rc={proc.returncode})!\n"
            f"stdout:\n{proc.stdout}\nstderr:\n{proc.stderr}"
        )

    for line in reversed(proc.stdout.splitlines()):
        line = line.strip()
        if line.startswith("{") and line.endswith("}"):
            return json.loads(line)
    raise AssertionError(f"Expected JSON output from harness, got:\n{proc.stdout}")


class TestCppExporter(KratosUnittest.TestCase):
    """End-to-end tests for Roadmap Section 2: baking SandboxForms into standalone C++ Elements."""

    def test_kernel_mode_export_compiles_and_matches_sandbox_element_and_condition(self):
        if not _has_fenicsx():
            self.skipTest("FEniCSx packages not installed")
        import basix.ufl
        import ufl

        # Non-trivial Quadrilateral2D4 form (tests Basix<->Kratos permutation + Properties + ds(1) Robin)
        mesh = ufl.Mesh(basix.ufl.element("Lagrange", "quadrilateral", 1, shape=(2,)))
        V = ufl.FunctionSpace(mesh, basix.ufl.element("Lagrange", "quadrilateral", 1))
        u = ufl.Coefficient(V)
        v = ufl.TestFunction(V)
        k = ufl.Constant(mesh)
        f = ufl.Constant(mesh)
        g = ufl.Constant(mesh)
        F = (
            (k * ufl.inner(ufl.grad(u), ufl.grad(v)) - f * v) * ufl.dx
            + (2.0 * u * v - g * v) * ufl.ds(1)
        )

        form = SandboxForm(
            F,
            unknown=u,
            variables={u: KM.TEMPERATURE},
            constants={
                k: ("Properties", KM.CONDUCTIVITY),
                f: ("Properties", KM.HEAT_FLUX),
                g: ("Properties", KM.FACE_HEAT_FLUX),
            },
            name="export_quad_poisson_robin",
        )

        # Reference runtime SandboxElement2D4N + SandboxCondition2D2N evaluation
        model = KM.Model()
        mp = model.CreateModelPart("RefQuad", 2)
        mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
        n1 = mp.CreateNewNode(1, 0.0, 0.0, 0.0)
        n2 = mp.CreateNewNode(2, 1.2, 0.1, 0.0)
        n3 = mp.CreateNewNode(3, 1.1, 0.9, 0.0)
        n4 = mp.CreateNewNode(4, -0.1, 0.8, 0.0)
        for node, val in ((n1, 1.0), (n2, 2.5), (n3, 4.0), (n4, 1.5)):
            node.AddDof(KM.TEMPERATURE)
            node.SetSolutionStepValue(KM.TEMPERATURE, val)

        props = mp.GetProperties()[1]
        props.SetValue(KM.CONDUCTIVITY, 3.0)
        props.SetValue(KM.HEAT_FLUX, 5.0)
        props.SetValue(KM.FACE_HEAT_FLUX, 2.0)

        form.register(mp, properties=props)
        elem = mp.CreateNewElement("SandboxElement2D4N", 1, [1, 2, 3, 4], props)
        cond = mp.CreateNewCondition("SandboxCondition2D2N", 1, [2, 3], props)
        # Basix facet 2 on Quadrilateral2D4 is Kratos vertices (1, 2) -> nodes 2, 3
        Sandbox.set_condition_parent_element(cond, elem, 2, 1)

        ref_lhs, ref_rhs = KM.Matrix(), KM.Vector()
        elem.CalculateLocalSystem(ref_lhs, ref_rhs, mp.ProcessInfo)
        ref_clhs, ref_crhs = KM.Matrix(), KM.Vector()
        cond.CalculateLocalSystem(ref_clhs, ref_crhs, mp.ProcessInfo)

        with tempfile.TemporaryDirectory(prefix="sandbox_export_kernel_") as td:
            out_dir = Path(td)
            files = form.export_cpp(
                output_dir=out_dir,
                class_name="BakedQuadPoissonElement",
                mode="kernel",
                application_name="MyThermalApplication",
            )
            for key in ("element_h", "element_cpp", "condition_h", "condition_cpp", "registration", "cmake", "test_cpp"):
                self.assertIn(key, files)
                self.assertTrue(files[key].is_file())

            # Confirm zero ufcx.h and zero SandboxApplication dependencies in exported C++
            for key in ("element_h", "element_cpp", "condition_h", "condition_cpp"):
                txt = files[key].read_text(encoding="utf-8")
                self.assertNotIn("#include <ufcx.h>", txt)
                self.assertNotIn('#include "ufcx.h"', txt)
                self.assertNotIn("kernel_registry.h", txt)
                self.assertNotIn("SANDBOX_KERNEL_ID", txt)
            reg_txt = files["registration"].read_text(encoding="utf-8")
            self.assertIn("KRATOS_REGISTER_ELEMENT", reg_txt)
            self.assertIn("KRATOS_REGISTER_CONDITION", reg_txt)

            # Compile standalone C++ against KratosCore and compare LHS/RHS to 1e-12
            harness = r"""
#include <iomanip>
#include <iostream>
#include "containers/model.h"
#include "geometries/line_2d_2.h"
#include "geometries/quadrilateral_2d_4.h"
#include "includes/stream_serializer.h"
#include "includes/variables.h"
#include "baked_quad_poisson_element.h"
#include "baked_quad_poisson_element_condition.h"

int main() {
    using namespace Kratos;
    Model model;
    auto& r_mp = model.CreateModelPart("BakedQuad", 2);
    r_mp.AddNodalSolutionStepVariable(TEMPERATURE);
    auto n1 = r_mp.CreateNewNode(1, 0.0, 0.0, 0.0);
    auto n2 = r_mp.CreateNewNode(2, 1.2, 0.1, 0.0);
    auto n3 = r_mp.CreateNewNode(3, 1.1, 0.9, 0.0);
    auto n4 = r_mp.CreateNewNode(4, -0.1, 0.8, 0.0);
    n1->AddDof(TEMPERATURE); n1->FastGetSolutionStepValue(TEMPERATURE) = 1.0;
    n2->AddDof(TEMPERATURE); n2->FastGetSolutionStepValue(TEMPERATURE) = 2.5;
    n3->AddDof(TEMPERATURE); n3->FastGetSolutionStepValue(TEMPERATURE) = 4.0;
    n4->AddDof(TEMPERATURE); n4->FastGetSolutionStepValue(TEMPERATURE) = 1.5;

    auto p_props = r_mp.CreateNewProperties(1);
    p_props->SetValue(CONDUCTIVITY, 3.0);
    p_props->SetValue(HEAT_FLUX, 5.0);
    p_props->SetValue(FACE_HEAT_FLUX, 2.0);

    auto p_geom = Kratos::make_shared<Quadrilateral2D4<Node>>(n1, n2, n3, n4);
    auto p_elem = Kratos::make_intrusive<BakedQuadPoissonElement>(1, p_geom, p_props);
    if (p_elem->Check(r_mp.GetProcessInfo()) != 0) return 2;

    auto p_cgeom = Kratos::make_shared<Line2D2<Node>>(n2, n3);
    auto p_cond = Kratos::make_intrusive<BakedQuadPoissonElementCondition>(1, p_cgeom, p_props);
    p_cond->SetParentElement(p_elem, 2, 1);
    if (p_cond->Check(r_mp.GetProcessInfo()) != 0) return 3;

    Matrix lhs, clhs;
    Vector rhs, crhs;
    p_elem->CalculateLocalSystem(lhs, rhs, r_mp.GetProcessInfo());
    p_cond->CalculateLocalSystem(clhs, crhs, r_mp.GetProcessInfo());

    std::cout << std::setprecision(16) << "{\"lhs\":[";
    for (std::size_t i = 0; i < 4; ++i)
        for (std::size_t j = 0; j < 4; ++j)
            std::cout << ((i || j) ? "," : "") << lhs(i, j);
    std::cout << "],\"rhs\":[";
    for (std::size_t i = 0; i < 4; ++i) std::cout << (i ? "," : "") << rhs[i];
    std::cout << "],\"clhs\":[";
    for (std::size_t i = 0; i < 4; ++i)
        for (std::size_t j = 0; j < 4; ++j)
            std::cout << ((i || j) ? "," : "") << clhs(i, j);
    std::cout << "],\"crhs\":[";
    for (std::size_t i = 0; i < 4; ++i) std::cout << (i ? "," : "") << crhs[i];
    std::cout << "]}\n";
    return 0;
}
"""
            res = _compile_and_run_standalone(
                out_dir, [files["element_cpp"], files["condition_cpp"]], harness
            )
            if res:
                lhs_baked = np.array(res["lhs"]).reshape(4, 4)
                rhs_baked = np.array(res["rhs"])
                clhs_baked = np.array(res["clhs"]).reshape(4, 4)
                crhs_baked = np.array(res["crhs"])

                self.assertLess(float(np.max(np.abs(lhs_baked - np.array(ref_lhs)))), 1e-12)
                self.assertLess(float(np.max(np.abs(rhs_baked - np.array(ref_rhs)))), 1e-12)
                self.assertLess(float(np.max(np.abs(clhs_baked - np.array(ref_clhs)))), 1e-12)
                self.assertLess(float(np.max(np.abs(crhs_baked - np.array(ref_crhs)))), 1e-12)

    def test_sympy_gauss_mode_export_compiles_and_matches_sandbox(self):
        if not _has_sympy():
            self.skipTest("sympy not installed")

        spec = SymPyFormSpec(
            geometry="Triangle2D3",
            unknown_var=KM.TEMPERATURE,
            value_size=1,
            residual_integrand=lambda u, gu, v, gv, c: c["k"] * (gu.T * gv)[0] - c["f"] * v,
            constants=[
                ("k", "Properties", KM.CONDUCTIVITY, 1),
                ("f", "Properties", KM.HEAT_FLUX, 1),
            ],
        )
        form = SandboxForm(spec, backend="sympy", name="sympy_poisson_2d3n")

        # Reference SandboxElement evaluation
        model = KM.Model()
        mp = model.CreateModelPart("RefSympy", 2)
        mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
        n1 = mp.CreateNewNode(1, 0.0, 0.0, 0.0)
        n2 = mp.CreateNewNode(2, 1.0, 0.0, 0.0)
        n3 = mp.CreateNewNode(3, 0.0, 1.0, 0.0)
        for node, val in ((n1, 1.0), (n2, 2.0), (n3, 4.0)):
            node.AddDof(KM.TEMPERATURE)
            node.SetSolutionStepValue(KM.TEMPERATURE, val)
        props = mp.GetProperties()[1]
        props.SetValue(KM.CONDUCTIVITY, 2.0)
        props.SetValue(KM.HEAT_FLUX, 6.0)
        form.register(mp, properties=props)
        elem = mp.CreateNewElement("SandboxElement2D3N", 1, [1, 2, 3], props)
        ref_lhs, ref_rhs = KM.Matrix(), KM.Vector()
        elem.CalculateLocalSystem(ref_lhs, ref_rhs, mp.ProcessInfo)

        with tempfile.TemporaryDirectory(prefix="sandbox_export_sympy_") as td:
            out_dir = Path(td)
            files = form.export_cpp(
                output_dir=out_dir,
                class_name="BakedSymbolicPoissonElement",
                mode="sympy_gauss",
            )
            cpp_txt = files["element_cpp"].read_text(encoding="utf-8")
            self.assertIn("ComputeGaussPointLHSContribution", cpp_txt)
            self.assertIn("ComputeGaussPointRHSContribution", cpp_txt)
            self.assertIn("ShapeFunctionsIntegrationPointsGradients", cpp_txt)
            self.assertNotIn("ufcx.h", cpp_txt)

            harness = r"""
#include <iomanip>
#include <iostream>
#include "containers/model.h"
#include "geometries/triangle_2d_3.h"
#include "includes/variables.h"
#include "baked_symbolic_poisson_element.h"

int main() {
    using namespace Kratos;
    Model model;
    auto& r_mp = model.CreateModelPart("BakedSympy", 2);
    r_mp.AddNodalSolutionStepVariable(TEMPERATURE);
    auto n1 = r_mp.CreateNewNode(1, 0.0, 0.0, 0.0);
    auto n2 = r_mp.CreateNewNode(2, 1.0, 0.0, 0.0);
    auto n3 = r_mp.CreateNewNode(3, 0.0, 1.0, 0.0);
    n1->AddDof(TEMPERATURE); n1->FastGetSolutionStepValue(TEMPERATURE) = 1.0;
    n2->AddDof(TEMPERATURE); n2->FastGetSolutionStepValue(TEMPERATURE) = 2.0;
    n3->AddDof(TEMPERATURE); n3->FastGetSolutionStepValue(TEMPERATURE) = 4.0;
    auto p_props = r_mp.CreateNewProperties(1);
    p_props->SetValue(CONDUCTIVITY, 2.0);
    p_props->SetValue(HEAT_FLUX, 6.0);

    auto p_geom = Kratos::make_shared<Triangle2D3<Node>>(n1, n2, n3);
    auto p_elem = Kratos::make_intrusive<BakedSymbolicPoissonElement>(1, p_geom, p_props);
    if (p_elem->Check(r_mp.GetProcessInfo()) != 0) return 2;

    Matrix lhs;
    Vector rhs;
    p_elem->CalculateLocalSystem(lhs, rhs, r_mp.GetProcessInfo());

    std::cout << std::setprecision(16) << "{\"lhs\":[";
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 3; ++j)
            std::cout << ((i || j) ? "," : "") << lhs(i, j);
    std::cout << "],\"rhs\":[";
    for (std::size_t i = 0; i < 3; ++i) std::cout << (i ? "," : "") << rhs[i];
    std::cout << "]}\n";
    return 0;
}
"""
            res = _compile_and_run_standalone(out_dir, [files["element_cpp"]], harness)
            if res:
                lhs_baked = np.array(res["lhs"]).reshape(3, 3)
                rhs_baked = np.array(res["rhs"])
                self.assertLess(float(np.max(np.abs(lhs_baked - np.array(ref_lhs)))), 1e-12)
                self.assertLess(float(np.max(np.abs(rhs_baked - np.array(ref_rhs)))), 1e-12)

    def test_templated_multi_geometry_export_kernel_and_sympy_gauss(self):
        if not _has_sympy():
            self.skipTest("sympy not installed")

        # --- Part A: Templated multi-geometry export in sympy_gauss mode (<2,3>, <2,4>, <3,4>) ---
        sym_forms = [
            SandboxForm(
                SymPyFormSpec(
                    geometry=gname,
                    unknown_var=KM.TEMPERATURE,
                    value_size=1,
                    residual_integrand=lambda u, gu, v, gv, c: c["k"] * (gu.T * gv)[0] - c["f"] * v,
                    constants=[
                        ("k", "Properties", KM.CONDUCTIVITY, 1),
                        ("f", "Properties", KM.HEAT_FLUX, 1),
                    ],
                ),
                backend="sympy",
            )
            for gname in ("Triangle2D3", "Quadrilateral2D4", "Tetrahedra3D4")
        ]

        with tempfile.TemporaryDirectory(prefix="sandbox_export_tpl_sympy_") as td:
            out_dir = Path(td)
            files = SandboxForm.export_templated_cpp(
                sym_forms,
                output_dir=out_dir,
                class_name="TemplatedSymbolicPoisson",
                mode="sympy_gauss",
            )
            cpp_txt = files["element_cpp"].read_text(encoding="utf-8")
            self.assertIn("template class TemplatedSymbolicPoisson<2, 3>;", cpp_txt)
            self.assertIn("template class TemplatedSymbolicPoisson<2, 4>;", cpp_txt)
            self.assertIn("template class TemplatedSymbolicPoisson<3, 4>;", cpp_txt)

            harness = r"""
#include <iomanip>
#include <iostream>
#include "containers/model.h"
#include "geometries/triangle_2d_3.h"
#include "geometries/quadrilateral_2d_4.h"
#include "geometries/tetrahedra_3d_4.h"
#include "includes/variables.h"
#include "templated_symbolic_poisson.h"

int main() {
    using namespace Kratos;
    Model model;
    auto& r_mp = model.CreateModelPart("TplSympy", 2);
    r_mp.AddNodalSolutionStepVariable(TEMPERATURE);
    auto n1 = r_mp.CreateNewNode(1, 0.0, 0.0, 0.0);
    auto n2 = r_mp.CreateNewNode(2, 1.0, 0.0, 0.0);
    auto n3 = r_mp.CreateNewNode(3, 1.0, 1.0, 0.0);
    auto n4 = r_mp.CreateNewNode(4, 0.0, 1.0, 0.0);
    auto n5 = r_mp.CreateNewNode(5, 0.0, 0.0, 1.0);
    for (auto& n : r_mp.Nodes()) n.AddDof(TEMPERATURE);
    auto p_props = r_mp.CreateNewProperties(1);
    p_props->SetValue(CONDUCTIVITY, 6.0);
    p_props->SetValue(HEAT_FLUX, 0.0);

    auto e_tri = Kratos::make_intrusive<TemplatedSymbolicPoisson<2, 3>>(
        1, Kratos::make_shared<Triangle2D3<Node>>(n1, n2, n4), p_props);
    auto e_quad = Kratos::make_intrusive<TemplatedSymbolicPoisson<2, 4>>(
        2, Kratos::make_shared<Quadrilateral2D4<Node>>(n1, n2, n3, n4), p_props);
    auto e_tet = Kratos::make_intrusive<TemplatedSymbolicPoisson<3, 4>>(
        3, Kratos::make_shared<Tetrahedra3D4<Node>>(n1, n2, n4, n5), p_props);

    if (e_tri->Check(r_mp.GetProcessInfo()) != 0) return 2;
    if (e_quad->Check(r_mp.GetProcessInfo()) != 0) return 3;
    if (e_tet->Check(r_mp.GetProcessInfo()) != 0) return 4;

    Matrix k_tri, k_quad, k_tet;
    Vector r_tri, r_quad, r_tet;
    e_tri->CalculateLocalSystem(k_tri, r_tri, r_mp.GetProcessInfo());
    e_quad->CalculateLocalSystem(k_quad, r_quad, r_mp.GetProcessInfo());
    e_tet->CalculateLocalSystem(k_tet, r_tet, r_mp.GetProcessInfo());

    // Analytic diagonals for k=6:
    // unit right tri: k_tri(0,0) = 6.0; unit square Q1: k_quad(0,0) = 6 * 2/3 = 4.0; unit tet: k_tet(0,0) = 3.0
    std::cout << std::setprecision(16)
              << "{\"tri00\":" << k_tri(0, 0)
              << ",\"quad00\":" << k_quad(0, 0)
              << ",\"tet00\":" << k_tet(0, 0) << "}\n";
    return 0;
}
"""
            res = _compile_and_run_standalone(out_dir, [files["element_cpp"]], harness)
            if res:
                self.assertAlmostEqual(res["tri00"], 6.0, places=12)
                self.assertAlmostEqual(res["quad00"], 4.0, places=12)
                self.assertAlmostEqual(res["tet00"], 3.0, places=12)

        # --- Part B: Templated multi-geometry export in kernel mode (FFCx 2D3N + 3D4N) ---
        if _has_fenicsx():
            import basix.ufl
            import ufl

            ffcx_forms = []
            for cell, dim in (("triangle", 2), ("tetrahedron", 3)):
                m = ufl.Mesh(basix.ufl.element("Lagrange", cell, 1, shape=(dim,)))
                V = ufl.FunctionSpace(m, basix.ufl.element("Lagrange", cell, 1))
                u = ufl.Coefficient(V)
                v = ufl.TestFunction(V)
                k = ufl.Constant(m)
                F = k * ufl.inner(ufl.grad(u), ufl.grad(v)) * ufl.dx
                ffcx_forms.append(
                    SandboxForm(F, unknown=u, variables={u: KM.TEMPERATURE}, constants={k: ("Properties", KM.CONDUCTIVITY)})
                )

            with tempfile.TemporaryDirectory(prefix="sandbox_export_tpl_kernel_") as td:
                out_dir = Path(td)
                files = SandboxForm.export_templated_cpp(
                    ffcx_forms,
                    output_dir=out_dir,
                    class_name="TemplatedKernelPoisson",
                    mode="kernel",
                )
                harness = r"""
#include <iomanip>
#include <iostream>
#include "containers/model.h"
#include "geometries/triangle_2d_3.h"
#include "geometries/tetrahedra_3d_4.h"
#include "includes/variables.h"
#include "templated_kernel_poisson.h"

int main() {
    using namespace Kratos;
    Model model;
    auto& r_mp = model.CreateModelPart("TplKernel", 2);
    r_mp.AddNodalSolutionStepVariable(TEMPERATURE);
    auto n1 = r_mp.CreateNewNode(1, 0.0, 0.0, 0.0);
    auto n2 = r_mp.CreateNewNode(2, 1.0, 0.0, 0.0);
    auto n3 = r_mp.CreateNewNode(3, 0.0, 1.0, 0.0);
    auto n4 = r_mp.CreateNewNode(4, 0.0, 0.0, 1.0);
    for (auto& n : r_mp.Nodes()) n.AddDof(TEMPERATURE);
    auto p_props = r_mp.CreateNewProperties(1);
    p_props->SetValue(CONDUCTIVITY, 6.0);

    auto e_tri = Kratos::make_intrusive<TemplatedKernelPoisson<2, 3>>(
        1, Kratos::make_shared<Triangle2D3<Node>>(n1, n2, n3), p_props);
    auto e_tet = Kratos::make_intrusive<TemplatedKernelPoisson<3, 4>>(
        2, Kratos::make_shared<Tetrahedra3D4<Node>>(n1, n2, n3, n4), p_props);
    Matrix k_tri, k_tet;
    Vector r_tri, r_tet;
    e_tri->CalculateLocalSystem(k_tri, r_tri, r_mp.GetProcessInfo());
    e_tet->CalculateLocalSystem(k_tet, r_tet, r_mp.GetProcessInfo());
    std::cout << std::setprecision(16)
              << "{\"tri00\":" << k_tri(0, 0)
              << ",\"tet00\":" << k_tet(0, 0) << "}\n";
    return 0;
}
"""
                res = _compile_and_run_standalone(out_dir, [files["element_cpp"]], harness)
                if res:
                    self.assertAlmostEqual(res["tri00"], 6.0, places=12)
                    self.assertAlmostEqual(res["tet00"], 3.0, places=12)


if __name__ == "__main__":
    KratosUnittest.main()
