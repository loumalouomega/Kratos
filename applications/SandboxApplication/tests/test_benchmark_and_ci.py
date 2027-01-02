"""Pure BSD-3-Clause tests for Section 9.2: CI/CD matrix workflow & performance benchmark runner."""

import contextlib
import json
import sys
import tempfile
from pathlib import Path

import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.SandboxApplication.benchmark_runner import (
    compare_against_baseline,
    format_markdown_report,
    run_benchmarks,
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


class TestBenchmarkAndCIWorkflow(KratosUnittest.TestCase):
    def test_pure_bsd_benchmark_runner_and_regression_gate(self):
        """Run pure-BSD benchmark suite, verify Markdown/JSON formatting and regression detection."""
        with _block_fenics_imports():
            report = run_benchmarks(nx=6, ny=6, repeats=2)
            self.assertEqual(report["schema_version"], 1)
            self.assertEqual(len(report["benchmarks"]), 2)

            for b in report["benchmarks"]:
                self.assertEqual(b["num_elements"], 36)
                self.assertTrue(b["cache_hit_verified"])
                self.assertGreater(b["cold_compile_ms"], 0.0)
                self.assertGreater(b["warm_cache_hit_ms"], 0.0)
                self.assertLess(b["warm_cache_hit_ms"], b["cold_compile_ms"])

            md = format_markdown_report(report)
            self.assertIn("| Benchmark |", md)
            self.assertIn("Poisson_Q4_PureBSD", md)
            self.assertIn("Elasticity2D_Q4_PureBSD", md)

            # Identical baseline passes
            ok_cmp = compare_against_baseline(report, report, max_regression_ratio=1.5)
            self.assertTrue(ok_cmp["ok"])
            self.assertEqual(ok_cmp["regressions"], [])

            # Artificially fast baseline triggers regression gate
            fast_baseline = json.loads(json.dumps(report))
            fast_baseline["benchmarks"][0]["batched_solve_us_per_elem"] *= 0.1
            fail_cmp = compare_against_baseline(report, fast_baseline, max_regression_ratio=1.5)
            self.assertFalse(fail_cmp["ok"])
            self.assertGreater(len(fail_cmp["regressions"]), 0)

    def test_github_actions_workflow_schema_and_jobs(self):
        """Validate .github/workflows/sandbox_application.yml covers Linux/macOS/Windows/MPI/pure-BSD/nightly."""
        repo_root = Path(__file__).resolve().parents[3]
        wf_path = repo_root / ".github" / "workflows" / "sandbox_application.yml"
        self.assertTrue(wf_path.is_file(), f"Missing CI workflow: {wf_path}")
        raw = wf_path.read_text(encoding="utf-8")

        required_jobs = [
            "linux-pure-bsd",
            "linux-full-and-mpi",
            "macos-apple-clang",
            "windows-msvc",
            "nightly-benchmarks",
        ]
        try:
            import yaml
            parsed = yaml.safe_load(raw)
            self.assertIsInstance(parsed, dict)
            jobs = parsed.get("jobs", {})
            for jname in required_jobs:
                self.assertIn(jname, jobs, f"Missing required CI job '{jname}'")
            # Verify GCC and Clang matrix on linux-pure-bsd
            compilers = jobs["linux-pure-bsd"]["strategy"]["matrix"]["compiler"]
            self.assertIn("gcc", compilers)
            self.assertIn("clang", compilers)
        except ImportError:
            for jname in required_jobs:
                self.assertIn(f"  {jname}:", raw)
            self.assertIn("compiler: [gcc, clang]", raw)

        # Verify strict FEniCSx-free check, MPI run, and nightly benchmark runner are wired
        self.assertIn("mpirun", raw)
        self.assertIn("benchmark_runner", raw)
        self.assertIn("Pure-BSD environment verified", raw)


if __name__ == "__main__":
    KratosUnittest.main()
