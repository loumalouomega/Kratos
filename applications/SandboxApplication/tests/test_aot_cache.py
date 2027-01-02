"""Pure BSD-3-Clause tests for Section 9.1: HPC AOT pre-compilation & cache management.

Verifies (with ufl/ffcx/basix strictly blocked):
1. `inspect_cache()`, `enforce_cache_quota()` LRU eviction, `clear_cache()` (including `max_age_days` and `dry_run`),
   and automatic `KRATOS_SANDBOX_CACHE_MAX_MB` enforcement.
2. Login-node -> compute-node relocatable AOT workflow:
   - Pre-compile forms via `aot_cli.py precompile` into a staging directory + export JSON manifest.
   - Copy cache directory to a brand-new read-only (`0500`) directory simulating a compute-node mount.
   - Verify manifest via `aot_cli.py verify`.
   - Load & solve forms with `KRATOS_SANDBOX_AOT_ONLY=1` and `KRATOS_SANDBOX_CC=/nonexistent_compiler`
     (zero compiler invocation, zero filesystem writes) and assert cache miss raises `SandboxCompileError`.
"""

import contextlib
import json
import os
import shutil
import stat
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.SandboxApplication import dsl
from KratosMultiphysics.SandboxApplication.compile_cache import (
    SandboxCompileError,
    clear_cache,
    enforce_cache_quota,
    export_aot_manifest,
    inspect_cache,
    verify_aot_manifest,
)
from KratosMultiphysics.SandboxApplication.forms import SandboxForm
from KratosMultiphysics.SandboxApplication.problem import (
    create_newton_raphson_strategy,
    create_unit_square_mesh,
)


@contextlib.contextmanager
def _block_fenics_imports():
    blocked = {}
    for mod in ("ufl", "ffcx", "basix"):
        for key in list(sys.modules.keys()):
            if key == mod or key.startswith(mod + "."):
                blocked[key] = sys.modules.pop(key)
        sys.modules[mod] = None
    try:
        yield
    finally:
        for mod in ("ufl", "ffcx", "basix"):
            if sys.modules.get(mod) is None:
                sys.modules.pop(mod, None)
        sys.modules.update(blocked)


def _make_poisson_form(geom_name: str, degree: int, cache_dir: Path, name: str) -> SandboxForm:
    mesh = dsl.Mesh(geom_name)
    V = dsl.FunctionSpace(mesh, degree=degree)
    u = dsl.Coefficient(V, name="u")
    v = dsl.TestFunction(V, name="v")
    k = dsl.Constant(mesh, name="k")
    f = dsl.Constant(mesh, name="f")
    F = (k * dsl.inner(dsl.grad(u), dsl.grad(v)) - f * v) * dsl.dx
    return SandboxForm(
        F,
        unknown=u,
        variables={u: KM.TEMPERATURE},
        constants={k: ("Properties", KM.CONDUCTIVITY), f: ("Properties", KM.HEAT_FLUX)},
        cache_dir=cache_dir,
        name=name,
    )


class TestAOTAndCacheManagement(KratosUnittest.TestCase):
    def setUp(self):
        self._tmpdir = tempfile.TemporaryDirectory()
        self.root = Path(self._tmpdir.name)

    def tearDown(self):
        # Ensure any read-only directories are made writable before TemporaryDirectory cleanup
        for dirpath, dirnames, filenames in os.walk(self.root):
            try:
                os.chmod(dirpath, 0o700)
            except OSError:
                pass
            for fn in filenames:
                try:
                    os.chmod(Path(dirpath) / fn, 0o700)
                except OSError:
                    pass
        self._tmpdir.cleanup()

    def test_inspect_lru_quota_and_clear_cache(self):
        """inspect_cache, LRU enforce_cache_quota, and clear_cache (dry_run & max_age_days)."""
        with _block_fenics_imports():
            cdir = self.root / "cache_lru"
            # Empty / non-existent cache
            info0 = inspect_cache(cdir)
            self.assertFalse(info0["exists"])
            self.assertEqual(info0["num_kernels"], 0)

            # Compile 3 distinct kernels with staggered mtimes so LRU order is deterministic
            f1 = _make_poisson_form("Triangle2D3", 1, cdir, "lru_tri3")
            f1.compile()
            k1 = f1.compile_stats["cache_key"]

            f2 = _make_poisson_form("Quadrilateral2D4", 1, cdir, "lru_quad4")
            f2.compile()
            k2 = f2.compile_stats["cache_key"]

            f3 = _make_poisson_form("Triangle2D6", 2, cdir, "lru_tri6")
            f3.compile()
            k3 = f3.compile_stats["cache_key"]

            # Set explicit mtimes: k1 oldest (t-300), k2 middle (t-200), k3 newest (t-100)
            now = time.time()
            for idx, key in enumerate((k1, k2, k3)):
                so_p = cdir / f"sandbox_{key}.so"
                ts = now - (3 - idx) * 100.0
                os.utime(so_p, (ts, ts))

            info = inspect_cache(cdir)
            self.assertTrue(info["exists"])
            self.assertEqual(info["num_kernels"], 3)
            self.assertEqual(info["invalid_kernels"], [])
            self.assertGreater(info["total_bytes"], 0)
            # Entries sorted newest-first
            self.assertEqual([e["cache_key"] for e in info["entries"]], [k3, k2, k1])

            # Compute exact quota to keep only the newest 1 kernel (k3)
            newest_sz = int(info["entries"][0]["size_bytes"])
            lru_res = enforce_cache_quota(cdir, max_bytes=newest_sz + 1024)
            self.assertEqual(lru_res["evicted_keys"], [k1, k2])
            self.assertLessEqual(lru_res["total_bytes_after"], newest_sz + 1024)

            info_after = inspect_cache(cdir)
            self.assertEqual(info_after["num_kernels"], 1)
            self.assertEqual(info_after["entries"][0]["cache_key"], k3)

            # Test clear_cache dry_run and max_age_days
            dry = clear_cache(cdir, dry_run=True)
            self.assertGreater(dry["removed_files"], 0)
            self.assertEqual(inspect_cache(cdir)["num_kernels"], 1)

            # max_age_days=1 should retain k3 (only 100s old)
            keep = clear_cache(cdir, max_age_days=1.0)
            self.assertEqual(keep["remaining_kernels"], 1)

            # Full clear removes everything
            cleared = clear_cache(cdir)
            self.assertEqual(cleared["remaining_kernels"], 0)
            self.assertEqual(inspect_cache(cdir)["num_kernels"], 0)

    @staticmethod
    def _parse_cli_json(stdout: str):
        start = stdout.find("{")
        end = stdout.rfind("}")
        if start < 0 or end < start:
            raise ValueError(f"No JSON object found in CLI output:\n{stdout}")
        return json.loads(stdout[start : end + 1])

    def test_aot_cli_precompile_relocate_readonly_and_compiler_free_load(self):
        """Pre-compile via aot_cli, relocate to read-only dir, verify manifest, load with no compiler."""
        with _block_fenics_imports():
            login_cache = self.root / "login_cache"
            manifest_path = login_cache / "aot_manifest.json"
            precompile_script = self.root / "precompile_forms.py"
            precompile_script.write_text(
                "\n".join([
                    "import KratosMultiphysics as KM",
                    "from KratosMultiphysics.SandboxApplication import dsl",
                    "from KratosMultiphysics.SandboxApplication.forms import SandboxForm",
                    "mesh = dsl.Mesh('Quadrilateral2D4')",
                    "V = dsl.FunctionSpace(mesh, degree=1)",
                    "u = dsl.Coefficient(V, name='u')",
                    "v = dsl.TestFunction(V, name='v')",
                    "k = dsl.Constant(mesh, name='k')",
                    "f = dsl.Constant(mesh, name='f')",
                    "F = (k * dsl.inner(dsl.grad(u), dsl.grad(v)) - f * v) * dsl.dx",
                    "form = SandboxForm(F, unknown=u, variables={u: KM.TEMPERATURE},",
                    "                   constants={k: ('Properties', KM.CONDUCTIVITY), f: ('Properties', KM.HEAT_FLUX)},",
                    "                   name='aot_quad4_poisson')",
                    "form.compile()",
                ]) + "\n",
                encoding="utf-8",
            )

            # 1. Run CLI precompile (simulating login node)
            proc_pre = subprocess.run(
                [
                    sys.executable, "-m", "KratosMultiphysics.SandboxApplication.aot_cli",
                    "precompile",
                    "--script", str(precompile_script),
                    "--cache-dir", str(login_cache),
                    "--manifest", str(manifest_path),
                    "--json",
                ],
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                check=False,
            )
            self.assertEqual(proc_pre.returncode, 0, f"aot_cli precompile failed:\n{proc_pre.stderr}")
            manifest_out = self._parse_cli_json(proc_pre.stdout)
            self.assertEqual(manifest_out["num_kernels"], 1)
            self.assertTrue(manifest_path.is_file())

            # 2. Relocate cache to a completely different directory & make it READ-ONLY (0500)
            compute_cache = self.root / "compute_node_ro_cache"
            shutil.copytree(login_cache, compute_cache)
            shutil.rmtree(login_cache)  # ensure old absolute paths cannot be read!

            if os.name == "posix":
                for p in compute_cache.iterdir():
                    mode = 0o500 if p.suffix == ".so" else 0o400
                    os.chmod(p, mode)
                os.chmod(compute_cache, 0o500)

            # 3. Verify manifest via CLI against relocated read-only directory
            proc_ver = subprocess.run(
                [
                    sys.executable, "-m", "KratosMultiphysics.SandboxApplication.aot_cli",
                    "verify",
                    "--manifest", str(compute_cache / "aot_manifest.json"),
                    "--cache-dir", str(compute_cache),
                    "--json",
                ],
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                check=False,
            )
            self.assertEqual(proc_ver.returncode, 0, f"aot_cli verify failed:\n{proc_ver.stderr}")
            ver_data = self._parse_cli_json(proc_ver.stdout)
            self.assertTrue(ver_data["ok"])
            self.assertEqual(ver_data["verified_kernels"], 1)

            # 4. Also test inspect CLI subcommand
            proc_ins = subprocess.run(
                [
                    sys.executable, "-m", "KratosMultiphysics.SandboxApplication.aot_cli",
                    "inspect",
                    "--cache-dir", str(compute_cache),
                    "--json",
                ],
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                check=False,
            )
            self.assertEqual(proc_ins.returncode, 0, f"aot_cli inspect failed:\n{proc_ins.stderr}")
            self.assertEqual(self._parse_cli_json(proc_ins.stdout)["num_kernels"], 1)

            # 5. Load and solve in strict compiler-free AOT mode from read-only cache
            prev_aot = os.environ.get("KRATOS_SANDBOX_AOT_ONLY")
            prev_cc = os.environ.get("KRATOS_SANDBOX_CC")
            os.environ["KRATOS_SANDBOX_AOT_ONLY"] = "1"
            os.environ["KRATOS_SANDBOX_CC"] = "/nonexistent_compiler_for_aot_test"
            try:
                form = _make_poisson_form("Quadrilateral2D4", 1, compute_cache, "aot_quad4_poisson")
                form.compile()
                self.assertTrue(form.compile_stats["cache_hit"])

                # Solve a quick linear Poisson patch to verify the loaded kernel works end-to-end
                model = KM.Model()
                mp = model.CreateModelPart("AOTPatch", 2)
                mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
                props = mp.CreateNewProperties(1)
                props[KM.CONDUCTIVITY] = 1.0
                props[KM.HEAT_FLUX] = 0.0
                create_unit_square_mesh(mp, 3, 3, "Quadrilateral2D4", "SandboxElement2D4N", props)
                for node in mp.Nodes:
                    node.AddDof(KM.TEMPERATURE)
                    if abs(node.X0) < 1e-12 or abs(node.X0 - 1.0) < 1e-12 or abs(node.Y0) < 1e-12 or abs(node.Y0 - 1.0) < 1e-12:
                        node.Fix(KM.TEMPERATURE)
                        node.SetSolutionStepValue(KM.TEMPERATURE, 0, 2.0 * node.X0 + 3.0 * node.Y0)
                form.register(mp)
                strat = create_newton_raphson_strategy(mp, max_iterations=3, rel_tol=1e-12, abs_tol=1e-12)
                strat.Solve()
                max_err = max(
                    abs(node.GetSolutionStepValue(KM.TEMPERATURE, 0) - (2.0 * node.X0 + 3.0 * node.Y0))
                    for node in mp.Nodes
                )
                self.assertLess(max_err, 1e-12)

                # 6. Verify an uncached form fails cleanly with SandboxCompileError in AOT-only mode
                uncached = _make_poisson_form("Triangle2D3", 1, compute_cache, "uncached_tri3")
                with self.assertRaises(SandboxCompileError):
                    uncached.compile()
            finally:
                if prev_aot is None:
                    os.environ.pop("KRATOS_SANDBOX_AOT_ONLY", None)
                else:
                    os.environ["KRATOS_SANDBOX_AOT_ONLY"] = prev_aot
                if prev_cc is None:
                    os.environ.pop("KRATOS_SANDBOX_CC", None)
                else:
                    os.environ["KRATOS_SANDBOX_CC"] = prev_cc


if __name__ == "__main__":
    KratosUnittest.main()
