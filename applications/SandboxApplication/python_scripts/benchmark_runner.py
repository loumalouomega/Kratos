"""Pure BSD-3-Clause performance benchmark runner for SandboxApplication CI & nightly tracking.

Measures cold JIT compile time, warm cache-hit time, single-element assembly,
SandboxBatchEvaluator throughput, and SandboxBlockBuilderAndSolver assembly
against standard ResidualBasedBlockBuilderAndSolver, emitting JSON and Markdown
reports with optional regression gating against a saved baseline JSON.

Usage:
    python3 -m KratosMultiphysics.SandboxApplication.benchmark_runner \
        --nx 16 --ny 16 --output-json bench.json --output-md bench.md
"""

from __future__ import annotations

import argparse
import json
import platform
import tempfile
import time
from pathlib import Path
from typing import Any, Dict, List, Optional

import KratosMultiphysics as KM
import KratosMultiphysics.SandboxApplication as Sandbox

from . import dsl
from .forms import SandboxForm
from .problem import create_newton_raphson_strategy, create_unit_square_mesh


def _bench_poisson_q4(nx: int, ny: int, cache_dir: Path, repeats: int = 3) -> Dict[str, Any]:
    mesh = dsl.Mesh("Quadrilateral2D4")
    V = dsl.FunctionSpace(mesh, degree=1)
    u = dsl.Coefficient(V, name="u")
    v = dsl.TestFunction(V, name="v")
    k = dsl.Constant(mesh, name="k")
    f = dsl.Constant(mesh, name="f")
    F = (k * dsl.inner(dsl.grad(u), dsl.grad(v)) - f * v) * dsl.dx

    # Cold compile
    t0 = time.perf_counter()
    form_cold = SandboxForm(
        F,
        unknown=u,
        variables={u: KM.TEMPERATURE},
        constants={k: ("Properties", KM.CONDUCTIVITY), f: ("Properties", KM.HEAT_FLUX)},
        cache_dir=cache_dir,
        name="bench_poisson_q4",
    )
    form_cold.compile()
    cold_ms = (time.perf_counter() - t0) * 1e3

    # Warm cache hit
    t1 = time.perf_counter()
    form_warm = SandboxForm(
        F,
        unknown=u,
        variables={u: KM.TEMPERATURE},
        constants={k: ("Properties", KM.CONDUCTIVITY), f: ("Properties", KM.HEAT_FLUX)},
        cache_dir=cache_dir,
        name="bench_poisson_q4",
    )
    form_warm.compile()
    warm_ms = (time.perf_counter() - t1) * 1e3

    # Build mesh and compare standard vs batched BuilderAndSolver assembly
    model = KM.Model()
    mp = model.CreateModelPart("BenchPoisson", 2)
    mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
    props = mp.CreateNewProperties(1)
    props[KM.CONDUCTIVITY] = 1.5
    props[KM.HEAT_FLUX] = 2.0
    create_unit_square_mesh(mp, nx, ny, "Quadrilateral2D4", "SandboxElement2D4N", props)
    for node in mp.Nodes:
        node.AddDof(KM.TEMPERATURE)
        if abs(node.X0) < 1e-12 or abs(node.X0 - 1.0) < 1e-12:
            node.Fix(KM.TEMPERATURE)
    form_warm.register(mp)

    n_elems = mp.NumberOfElements()
    strat_std = create_newton_raphson_strategy(mp, max_iterations=2, use_batched_builder=False)
    strat_bat = create_newton_raphson_strategy(mp, max_iterations=2, use_batched_builder=True)

    # Warmup
    strat_std.Solve()
    strat_bat.Solve()

    t_std0 = time.perf_counter()
    for _ in range(repeats):
        for node in mp.Nodes:
            if not node.IsFixed(KM.TEMPERATURE):
                node.SetSolutionStepValue(KM.TEMPERATURE, 0, 0.0)
        strat_std.Solve()
    std_us_per_elem = ((time.perf_counter() - t_std0) / (repeats * n_elems)) * 1e6

    t_bat0 = time.perf_counter()
    for _ in range(repeats):
        for node in mp.Nodes:
            if not node.IsFixed(KM.TEMPERATURE):
                node.SetSolutionStepValue(KM.TEMPERATURE, 0, 0.0)
        strat_bat.Solve()
    bat_us_per_elem = ((time.perf_counter() - t_bat0) / (repeats * n_elems)) * 1e6

    return {
        "name": "Poisson_Q4_PureBSD",
        "num_elements": int(n_elems),
        "cold_compile_ms": round(cold_ms, 3),
        "warm_cache_hit_ms": round(warm_ms, 3),
        "cache_hit_verified": bool(form_warm.compile_stats["cache_hit"]),
        "standard_solve_us_per_elem": round(std_us_per_elem, 3),
        "batched_solve_us_per_elem": round(bat_us_per_elem, 3),
        "speedup_ratio": round(std_us_per_elem / max(1e-9, bat_us_per_elem), 3),
    }


def _bench_elasticity_q4(nx: int, ny: int, cache_dir: Path, repeats: int = 3) -> Dict[str, Any]:
    mesh = dsl.Mesh("Quadrilateral2D4")
    V = dsl.FunctionSpace(mesh, degree=1, shape=(2,))
    u = dsl.Coefficient(V, name="u")
    v = dsl.TestFunction(V, name="v")
    E = dsl.Constant(mesh, name="E")
    nu = dsl.Constant(mesh, name="nu")
    lam = E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu))
    mu = E / (2.0 * (1.0 + nu))
    eps_u = dsl.sym(dsl.grad(u))
    eps_v = dsl.sym(dsl.grad(v))
    sigma = lam * dsl.tr(eps_u) * dsl.Identity(2) + 2.0 * mu * eps_u
    F = dsl.inner(sigma, eps_v) * dsl.dx

    t0 = time.perf_counter()
    f_cold = SandboxForm(
        F,
        unknown=u,
        variables={u: KM.DISPLACEMENT},
        constants={E: ("Properties", KM.YOUNG_MODULUS), nu: ("Properties", KM.POISSON_RATIO)},
        cache_dir=cache_dir,
        name="bench_elasticity_q4",
    )
    f_cold.compile()
    cold_ms = (time.perf_counter() - t0) * 1e3

    t1 = time.perf_counter()
    f_warm = SandboxForm(
        F,
        unknown=u,
        variables={u: KM.DISPLACEMENT},
        constants={E: ("Properties", KM.YOUNG_MODULUS), nu: ("Properties", KM.POISSON_RATIO)},
        cache_dir=cache_dir,
        name="bench_elasticity_q4",
    )
    f_warm.compile()
    warm_ms = (time.perf_counter() - t1) * 1e3

    model = KM.Model()
    mp = model.CreateModelPart("BenchElast", 2)
    mp.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
    props = mp.CreateNewProperties(1)
    props[KM.YOUNG_MODULUS] = 1e5
    props[KM.POISSON_RATIO] = 0.3
    create_unit_square_mesh(mp, nx, ny, "Quadrilateral2D4", "SandboxElement2D4N", props)
    for node in mp.Nodes:
        node.AddDof(KM.DISPLACEMENT_X)
        node.AddDof(KM.DISPLACEMENT_Y)
        if abs(node.X0) < 1e-12:
            node.Fix(KM.DISPLACEMENT_X)
            node.Fix(KM.DISPLACEMENT_Y)
        elif abs(node.X0 - 1.0) < 1e-12:
            node.Fix(KM.DISPLACEMENT_X)
            node.SetSolutionStepValue(KM.DISPLACEMENT_X, 0, 0.01)
    f_warm.register(mp)

    n_elems = mp.NumberOfElements()
    # Benchmark pure C++ element evaluation via SandboxBatchEvaluator vs Python loop
    t_loop0 = time.perf_counter()
    lhs = KM.Matrix()
    rhs = KM.Vector()
    pi = mp.ProcessInfo
    for _ in range(repeats):
        for elem in mp.Elements:
            elem.CalculateLocalSystem(lhs, rhs, pi)
    loop_us = ((time.perf_counter() - t_loop0) / (repeats * n_elems)) * 1e6

    t_bat0 = time.perf_counter()
    for _ in range(repeats):
        Sandbox.evaluate_cell_batch(mp, f_warm.bundle, 16)
    bat_us = ((time.perf_counter() - t_bat0) / (repeats * n_elems)) * 1e6

    return {
        "name": "Elasticity2D_Q4_PureBSD",
        "num_elements": int(n_elems),
        "cold_compile_ms": round(cold_ms, 3),
        "warm_cache_hit_ms": round(warm_ms, 3),
        "cache_hit_verified": bool(f_warm.compile_stats["cache_hit"]),
        "element_loop_us_per_elem": round(loop_us, 3),
        "batch_eval_us_per_elem": round(bat_us, 3),
        "speedup_ratio": round(loop_us / max(1e-9, bat_us), 3),
    }


def run_benchmarks(nx: int = 16, ny: int = 16, repeats: int = 3) -> Dict[str, Any]:
    """Run all pure-BSD SandboxApplication micro-benchmarks in an isolated temp cache."""
    with tempfile.TemporaryDirectory() as tmpdir:
        cdir = Path(tmpdir)
        results = [
            _bench_poisson_q4(nx, ny, cdir, repeats=repeats),
            _bench_elasticity_q4(nx, ny, cdir, repeats=repeats),
        ]
    return {
        "schema_version": 1,
        "system": platform.system(),
        "machine": platform.machine(),
        "python_version": platform.python_version(),
        "abi_version": int(Sandbox.SANDBOX_KERNEL_ABI_VERSION),
        "mesh_grid": [int(nx), int(ny)],
        "repeats": int(repeats),
        "benchmarks": results,
    }


def format_markdown_report(report: Dict[str, Any]) -> str:
    """Format benchmark JSON report as a clean GitHub-flavored Markdown table."""
    lines = [
        "### SandboxApplication Pure-BSD Performance Benchmarks",
        "",
        f"- **Platform**: `{report['system']} / {report['machine']}` (Python `{report['python_version']}`, ABI v`{report['abi_version']}`)",
        f"- **Mesh**: `{report['mesh_grid'][0]}x{report['mesh_grid'][1]}` ({report['repeats']} repeats)",
        "",
        "| Benchmark | Elements | Cold JIT (ms) | Warm Cache (ms) | Baseline (us/elem) | Batched (us/elem) | Speedup |",
        "|-----------|---------:|--------------:|----------------:|-------------------:|------------------:|--------:|",
    ]
    for b in report["benchmarks"]:
        base_us = b.get("standard_solve_us_per_elem", b.get("element_loop_us_per_elem", 0.0))
        bat_us = b.get("batched_solve_us_per_elem", b.get("batch_eval_us_per_elem", 0.0))
        lines.append(
            f"| `{b['name']}` | {b['num_elements']} | {b['cold_compile_ms']:.1f} | "
            f"{b['warm_cache_hit_ms']:.2f} | {base_us:.2f} | {bat_us:.2f} | {b['speedup_ratio']:.2f}x |"
        )
    return "\n".join(lines) + "\n"


def compare_against_baseline(
    current: Dict[str, Any],
    baseline: Dict[str, Any],
    max_regression_ratio: float = 1.5,
) -> Dict[str, Any]:
    """Compare current benchmark results against a saved baseline JSON and flag regressions."""
    base_by_name = {b["name"]: b for b in baseline.get("benchmarks", [])}
    regressions: List[str] = []
    for cur in current.get("benchmarks", []):
        ref = base_by_name.get(cur["name"])
        if ref is None:
            continue
        for metric in ("warm_cache_hit_ms", "batched_solve_us_per_elem", "batch_eval_us_per_elem"):
            if metric in cur and metric in ref and float(ref[metric]) > 0.0:
                ratio = float(cur[metric]) / float(ref[metric])
                if ratio > max_regression_ratio:
                    regressions.append(
                        f"{cur['name']}.{metric}: {cur[metric]} vs baseline {ref[metric]} ({ratio:.2f}x > {max_regression_ratio:.2f}x)"
                    )
    return {
        "ok": len(regressions) == 0,
        "max_regression_ratio": float(max_regression_ratio),
        "regressions": regressions,
    }


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="Run SandboxApplication pure-BSD benchmarks.")
    parser.add_argument("--nx", type=int, default=16)
    parser.add_argument("--ny", type=int, default=16)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--output-json", default=None)
    parser.add_argument("--output-md", default=None)
    parser.add_argument("--baseline-json", default=None)
    parser.add_argument("--max-regression-ratio", type=float, default=1.5)
    args = parser.parse_args(argv)

    report = run_benchmarks(nx=args.nx, ny=args.ny, repeats=args.repeats)
    md = format_markdown_report(report)
    print(md)

    if args.output_json:
        Path(args.output_json).write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    if args.output_md:
        Path(args.output_md).write_text(md, encoding="utf-8")

    if args.baseline_json:
        baseline = json.loads(Path(args.baseline_json).read_text(encoding="utf-8"))
        cmp_res = compare_against_baseline(report, baseline, max_regression_ratio=args.max_regression_ratio)
        if not cmp_res["ok"]:
            print("PERFORMANCE REGRESSION DETECTED:")
            for r in cmp_res["regressions"]:
                print(f"  - {r}")
            return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
