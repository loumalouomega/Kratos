"""Pure BSD-3-Clause CLI for HPC ahead-of-time (AOT) pre-compilation and cache management.

Usage examples:
    python3 -m KratosMultiphysics.SandboxApplication.aot_cli inspect --cache-dir /path/to/cache
    python3 -m KratosMultiphysics.SandboxApplication.aot_cli precompile --script forms_setup.py --cache-dir /path/to/cache --manifest /path/to/cache/aot_manifest.json
    python3 -m KratosMultiphysics.SandboxApplication.aot_cli verify --manifest /path/to/cache/aot_manifest.json --cache-dir /path/to/cache
    python3 -m KratosMultiphysics.SandboxApplication.aot_cli prune --max-mb 128 --cache-dir /path/to/cache
    python3 -m KratosMultiphysics.SandboxApplication.aot_cli clear --max-age-days 30 --cache-dir /path/to/cache
"""

from __future__ import annotations

import argparse
import json
import os
import runpy
import sys
from pathlib import Path
from typing import List, Optional

from .compile_cache import (
    clear_cache,
    enforce_cache_quota,
    export_aot_manifest,
    get_default_cache_dir,
    inspect_cache,
    verify_aot_manifest,
)


def _fmt_bytes(num_bytes: int) -> str:
    val = float(num_bytes)
    for unit in ("B", "KiB", "MiB", "GiB"):
        if val < 1024.0 or unit == "GiB":
            return f"{val:.1f} {unit}" if unit != "B" else f"{int(val)} B"
        val /= 1024.0
    return f"{num_bytes} B"


def _cmd_inspect(args: argparse.Namespace) -> int:
    info = inspect_cache(Path(args.cache_dir) if args.cache_dir else None)
    if args.json:
        print(json.dumps(info, indent=2, sort_keys=True))
    else:
        print(f"Cache directory : {info['cache_dir']} (exists={info['exists']})")
        print(f"Compiled kernels: {info['num_kernels']} (invalid SHA-256: {len(info['invalid_kernels'])})")
        print(f"Native metadata : {info['num_meta_files']}")
        print(f"Total disk usage: {_fmt_bytes(int(info['total_bytes']))}")
        for entry in info["entries"]:
            status = "OK" if entry["sha256_valid"] else "INVALID"
            print(
                f"  - {entry['cache_key'][:16]}...  {entry['so_file']}  "
                f"{_fmt_bytes(int(entry['size_bytes']))}  [{status}]  "
                f"metas={len(entry['meta_files'])}"
            )
    return 0 if not info["invalid_kernels"] else 2


def _cmd_clear(args: argparse.Namespace) -> int:
    res = clear_cache(
        cache_dir=Path(args.cache_dir) if args.cache_dir else None,
        max_age_days=args.max_age_days,
        dry_run=bool(args.dry_run),
    )
    if args.json:
        print(json.dumps(res, indent=2, sort_keys=True))
    else:
        tag = "[dry-run] " if res["dry_run"] else ""
        print(
            f"{tag}Removed {res['removed_files']} file(s), freed {_fmt_bytes(int(res['freed_bytes']))}; "
            f"{res['remaining_kernels']} kernel(s) remaining."
        )
    return 0


def _cmd_prune(args: argparse.Namespace) -> int:
    max_bytes = int(float(args.max_mb) * 1024.0 * 1024.0)
    res = enforce_cache_quota(
        cache_dir=Path(args.cache_dir) if args.cache_dir else None,
        max_bytes=max_bytes,
        dry_run=bool(args.dry_run),
    )
    if args.json:
        print(json.dumps(res, indent=2, sort_keys=True))
    else:
        print(
            f"Evicted {len(res['evicted_keys'])} kernel(s) ({res['removed_files']} files, "
            f"freed {_fmt_bytes(int(res['freed_bytes']))}); remaining {_fmt_bytes(int(res['total_bytes_after']))}."
        )
    return 0


def _cmd_export_manifest(args: argparse.Namespace) -> int:
    cdir = Path(args.cache_dir) if args.cache_dir else get_default_cache_dir()
    mpath = Path(args.manifest) if args.manifest else (cdir / "aot_manifest.json")
    manifest = export_aot_manifest(cache_dir=cdir, manifest_path=mpath)
    if args.json:
        print(json.dumps(manifest, indent=2, sort_keys=True))
    else:
        print(f"Exported AOT manifest ({manifest['num_kernels']} kernels) to {mpath}")
    return 0


def _cmd_precompile(args: argparse.Namespace) -> int:
    script_path = Path(args.script).resolve()
    if not script_path.is_file():
        print(f"Error: script not found: {script_path}", file=sys.stderr)
        return 1
    cdir = Path(args.cache_dir).resolve() if args.cache_dir else get_default_cache_dir()
    prev_env = os.environ.get("KRATOS_SANDBOX_CACHE_DIR")
    prev_aot = os.environ.get("KRATOS_SANDBOX_AOT_ONLY")
    os.environ["KRATOS_SANDBOX_CACHE_DIR"] = str(cdir)
    os.environ.pop("KRATOS_SANDBOX_AOT_ONLY", None)
    try:
        runpy.run_path(str(script_path), run_name="__main__")
    finally:
        if prev_env is None:
            os.environ.pop("KRATOS_SANDBOX_CACHE_DIR", None)
        else:
            os.environ["KRATOS_SANDBOX_CACHE_DIR"] = prev_env
        if prev_aot is not None:
            os.environ["KRATOS_SANDBOX_AOT_ONLY"] = prev_aot

    mpath = Path(args.manifest) if args.manifest else (cdir / "aot_manifest.json")
    manifest = export_aot_manifest(cache_dir=cdir, manifest_path=mpath)
    if args.json:
        print(json.dumps(manifest, indent=2, sort_keys=True))
    else:
        print(f"Pre-compiled {manifest['num_kernels']} kernel(s) into {cdir} (manifest: {mpath})")
    return 0


def _cmd_verify(args: argparse.Namespace) -> int:
    cdir = Path(args.cache_dir) if args.cache_dir else None
    res = verify_aot_manifest(Path(args.manifest), cache_dir=cdir)
    if args.json:
        print(json.dumps(res, indent=2, sort_keys=True))
    else:
        status = "OK" if res["ok"] else "FAILED"
        print(
            f"AOT manifest verification: {status} "
            f"({res['verified_kernels']}/{res['expected_kernels']} kernels verified)"
        )
        for mf in res["missing_files"]:
            print(f"  MISSING: {mf}")
        for mm in res["mismatched_files"]:
            print(f"  MISMATCH: {mm}")
    return 0 if res["ok"] else 2


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="python3 -m KratosMultiphysics.SandboxApplication.aot_cli",
        description="SandboxApplication HPC AOT pre-compilation and kernel cache manager.",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_ins = sub.add_parser("inspect", help="Inspect cached kernels, disk usage, and SHA-256 validity.")
    p_ins.add_argument("--cache-dir", default=None)
    p_ins.add_argument("--json", action="store_true")
    p_ins.set_defaults(func=_cmd_inspect)

    p_clr = sub.add_parser("clear", help="Clear all or expired cached kernels.")
    p_clr.add_argument("--cache-dir", default=None)
    p_clr.add_argument("--max-age-days", type=float, default=None)
    p_clr.add_argument("--dry-run", action="store_true")
    p_clr.add_argument("--json", action="store_true")
    p_clr.set_defaults(func=_cmd_clear)

    p_prn = sub.add_parser("prune", help="Enforce an LRU disk quota (in MiB) on the cache.")
    p_prn.add_argument("--cache-dir", default=None)
    p_prn.add_argument("--max-mb", type=float, required=True)
    p_prn.add_argument("--dry-run", action="store_true")
    p_prn.add_argument("--json", action="store_true")
    p_prn.set_defaults(func=_cmd_prune)

    p_exp = sub.add_parser("export-manifest", help="Export a portable JSON AOT manifest for the cache.")
    p_exp.add_argument("--cache-dir", default=None)
    p_exp.add_argument("--manifest", default=None)
    p_exp.add_argument("--json", action="store_true")
    p_exp.set_defaults(func=_cmd_export_manifest)

    p_pre = sub.add_parser("precompile", help="Run a Python form script to populate the cache and export an AOT manifest.")
    p_pre.add_argument("--script", required=True)
    p_pre.add_argument("--cache-dir", default=None)
    p_pre.add_argument("--manifest", default=None)
    p_pre.add_argument("--json", action="store_true")
    p_pre.set_defaults(func=_cmd_precompile)

    p_ver = sub.add_parser("verify", help="Verify an AOT manifest against a cache directory.")
    p_ver.add_argument("--manifest", required=True)
    p_ver.add_argument("--cache-dir", default=None)
    p_ver.add_argument("--json", action="store_true")
    p_ver.set_defaults(func=_cmd_verify)

    return parser


def main(argv: Optional[List[str]] = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    return int(args.func(args))


if __name__ == "__main__":
    raise SystemExit(main())
