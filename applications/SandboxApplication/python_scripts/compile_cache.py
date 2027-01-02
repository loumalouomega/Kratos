"""Content-addressed, file-locked, MPI-safe C kernel compile cache.

Security & robustness guarantees:
- Cache directory permissions enforced to 0700 on POSIX.
- Cache key is SHA-256 of (C source, backend/package versions, compiler, flags, ABI version).
- File lock (fcntl.flock on POSIX) prevents concurrent compile races across processes.
- In MPI runs, only rank 0 compiles while other ranks wait at DataCommunicator.Barrier().
- Before dlopen, the compiled .so file's SHA-256 is verified against its recorded digest.
- Compilation failures raise SandboxCompileError with form summary, .c path, and stderr.
"""

from __future__ import annotations

import hashlib
import json
import os
import platform
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple

try:
    import fcntl
except ImportError:
    fcntl = None  # Windows fallback


class SandboxCompileError(RuntimeError):
    """Raised when runtime C kernel compilation fails."""


def get_default_cache_dir() -> Path:
    env_dir = os.environ.get("KRATOS_SANDBOX_CACHE_DIR")
    if env_dir:
        return Path(env_dir)
    xdg = os.environ.get("XDG_CACHE_HOME")
    base = Path(xdg) if xdg else Path.home() / ".cache"
    return base / "kratos_sandbox"


def _ensure_secure_cache_dir(cache_dir: Path) -> None:
    cache_dir.mkdir(parents=True, exist_ok=True)
    if os.name == "posix":
        os.chmod(cache_dir, 0o700)


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def compute_cache_key(
    c_source: str,
    backend_name: str,
    package_versions: Dict[str, str],
    compiler: str,
    compile_flags: Iterable[str],
    abi_version: int,
) -> str:
    payload = {
        "abi_version": abi_version,
        "backend": backend_name,
        "compiler": compiler,
        "flags": list(compile_flags),
        "machine": platform.machine(),
        "system": platform.system(),
        "versions": dict(sorted(package_versions.items())),
        "c_source_sha256": _sha256_bytes(c_source.encode("utf-8")),
    }
    encoded = json.dumps(payload, sort_keys=True).encode("utf-8")
    return _sha256_bytes(encoded)


def shared_library_suffix(platform_name: Optional[str] = None) -> str:
    plat = (platform_name or sys.platform).lower()
    if plat.startswith("win32") or plat.startswith("cygwin"):
        return ".dll"
    if plat.startswith("darwin"):
        return ".dylib"
    return ".so"


def is_msvc_compiler(compiler: str) -> bool:
    name = Path(compiler).name.lower()
    return name in ("cl", "cl.exe")


def _default_compiler(platform_name: Optional[str] = None) -> str:
    plat = (platform_name or sys.platform).lower()
    candidates = [os.environ.get("KRATOS_SANDBOX_CC"), os.environ.get("CC")]
    if plat.startswith("win32"):
        candidates.extend(["cl", "clang", "gcc"])
    elif plat.startswith("darwin"):
        candidates.extend(["clang", "cc", "gcc"])
    else:
        candidates.extend(["gcc", "clang", "cc"])
    for candidate in candidates:
        if candidate and shutil.which(candidate):
            return candidate
    raise SandboxCompileError(
        "No C compiler found on PATH (checked KRATOS_SANDBOX_CC, CC, and platform defaults)."
    )


def build_compile_command(
    compiler: str,
    c_path: Path,
    out_path: Path,
    include_dirs: Optional[List[str]] = None,
    extra_compile_args: Optional[List[str]] = None,
    platform_name: Optional[str] = None,
    export_symbols: Optional[List[str]] = None,
) -> Tuple[List[str], List[str]]:
    """Build a platform-appropriate shared-library compile command.

    Returns:
        (command_list, cache_relevant_flags)
    """
    plat = (platform_name or sys.platform).lower()
    inc_dirs = [str(p) for p in (include_dirs or [])]
    extra_args = list(extra_compile_args or [])
    exports = list(export_symbols or [])

    if is_msvc_compiler(compiler):
        flags = ["/nologo", "/O2", "/LD", "/std:c17", "/Drestrict=__restrict"] + extra_args
        cmd = [compiler] + flags
        for inc in inc_dirs:
            cmd.append(f"/I{inc}")
        cmd.append(str(c_path))
        cmd.append(f"/Fe:{out_path}")
        if exports:
            cmd.append("/link")
            for sym in exports:
                cmd.append(f"/EXPORT:{sym}")
        return cmd, flags + [f"/EXPORT:{s}" for s in exports]

    if plat.startswith("darwin"):
        flags = ["-std=c17", "-O3", "-fPIC", "-dynamiclib"] + extra_args
        cmd = [compiler] + flags
        for inc in inc_dirs:
            cmd.extend(["-I", inc])
        cmd.extend([str(c_path), "-o", str(out_path)])
        return cmd, flags

    flags = ["-std=c17", "-O3", "-fPIC", "-shared"] + extra_args
    cmd = [compiler] + flags
    for inc in inc_dirs:
        cmd.extend(["-I", inc])
    cmd.extend([str(c_path), "-o", str(out_path), "-lm"])
    return cmd, flags


def _lock_file(fh) -> None:
    if fcntl is not None:
        fcntl.flock(fh.fileno(), fcntl.LOCK_EX)
    elif sys.platform.startswith("win32"):
        import msvcrt
        msvcrt.locking(fh.fileno(), msvcrt.LK_LOCK, 1)


def _unlock_file(fh) -> None:
    if fcntl is not None:
        fcntl.flock(fh.fileno(), fcntl.LOCK_UN)
    elif sys.platform.startswith("win32"):
        import msvcrt
        msvcrt.locking(fh.fileno(), msvcrt.LK_UNLCK, 1)


def _verify_cached_so(so_path: Path, digest_path: Path) -> bool:
    if not so_path.is_file() or not digest_path.is_file():
        return False
    expected = digest_path.read_text(encoding="utf-8").strip()
    actual = _sha256_file(so_path)
    if actual != expected:
        raise SandboxCompileError(
            f"SHA-256 mismatch for cached kernel library '{so_path}': "
            f"expected {expected}, got {actual}. Refusing to dlopen."
        )
    return True


def is_aot_only(aot_only: Optional[bool] = None) -> bool:
    """Return True when compiler-free read-only AOT mode is requested."""
    if aot_only is not None:
        return bool(aot_only)
    val = os.environ.get("KRATOS_SANDBOX_AOT_ONLY", "").strip().lower()
    return val in ("1", "true", "yes", "on")


def get_cache_max_bytes() -> Optional[int]:
    """Return configured LRU cache quota in bytes from KRATOS_SANDBOX_CACHE_MAX_MB, or None."""
    raw = os.environ.get("KRATOS_SANDBOX_CACHE_MAX_MB", "").strip()
    if not raw:
        return None
    mb = float(raw)
    if mb <= 0.0:
        return None
    return int(mb * 1024.0 * 1024.0)


def _touch_best_effort(path: Path) -> None:
    """Update mtime/atime for LRU tracking; ignore errors on read-only mounts."""
    try:
        os.utime(path, None)
    except OSError:
        pass


def _resolve_aot_compiler_name(platform_name: Optional[str] = None) -> str:
    """Determine compiler identifier without requiring the binary to exist on PATH."""
    try:
        return _default_compiler(platform_name)
    except SandboxCompileError:
        for env_key in ("KRATOS_SANDBOX_CC", "CC"):
            val = os.environ.get(env_key)
            if val:
                return val
        plat = (platform_name or sys.platform).lower()
        if plat.startswith("win32"):
            return "cl"
        if plat.startswith("darwin"):
            return "clang"
        return "gcc"


def compile_c_library(
    c_source: str,
    backend_name: str,
    package_versions: Dict[str, str],
    include_dirs: Optional[List[str]] = None,
    extra_compile_args: Optional[List[str]] = None,
    cache_dir: Optional[Path] = None,
    form_description: str = "",
    data_communicator=None,
    export_symbols: Optional[List[str]] = None,
    aot_only: Optional[bool] = None,
) -> Tuple[Path, str, bool, float]:
    """Compile C source into a cached shared library.

    When `aot_only=True` or `KRATOS_SANDBOX_AOT_ONLY=1`, operates in strict
    read-only / compiler-free mode: verifies and loads pre-compiled shared
    libraries without creating lock files or invoking any compiler, and raises
    `SandboxCompileError` on cache miss.

    Returns:
        (so_path, cache_key, cache_hit, elapsed_seconds)
    """
    import KratosMultiphysics.SandboxApplication as Sandbox

    t0 = time.perf_counter()
    cdir = Path(cache_dir) if cache_dir is not None else get_default_cache_dir()
    strict_aot = is_aot_only(aot_only)
    compiler = _resolve_aot_compiler_name() if strict_aot else _default_compiler()
    inc_dirs = [str(p) for p in (include_dirs or [])]
    extra_args = list(extra_compile_args or [])
    suffix = shared_library_suffix()
    _, cache_flags = build_compile_command(
        compiler=compiler,
        c_path=Path("kernel.c"),
        out_path=Path(f"kernel{suffix}"),
        include_dirs=inc_dirs,
        extra_compile_args=extra_args,
        export_symbols=export_symbols,
    )
    abi_ver = int(Sandbox.SANDBOX_KERNEL_ABI_VERSION)

    cache_key = compute_cache_key(
        c_source=c_source,
        backend_name=backend_name,
        package_versions=package_versions,
        compiler=compiler,
        compile_flags=cache_flags,
        abi_version=abi_ver,
    )

    is_distributed = (
        data_communicator is not None and data_communicator.IsDistributed()
    )
    rank = data_communicator.Rank() if is_distributed else 0

    so_path = cdir / f"sandbox_{cache_key}{suffix}"
    c_path = cdir / f"sandbox_{cache_key}.c"
    digest_path = cdir / f"sandbox_{cache_key}.sha256"
    lock_path = cdir / f"sandbox_{cache_key}.lock"

    # Strict read-only / compiler-free AOT fast path (no lock files, no writes)
    if strict_aot:
        if _verify_cached_so(so_path, digest_path):
            _touch_best_effort(so_path)
            elapsed = time.perf_counter() - t0
            return so_path, cache_key, True, elapsed
        raise SandboxCompileError(
            f"AOT-only mode enabled (KRATOS_SANDBOX_AOT_ONLY=1) and cached kernel was not found.\n"
            f"Form: {form_description or '<unnamed>'}\n"
            f"Expected library: {so_path}\n"
            f"Pre-compile on a login node using `aot_cli precompile` before running on compute nodes."
        )

    cache_hit = False

    if rank == 0:
        _ensure_secure_cache_dir(cdir)
        lock_fh = open(lock_path, "w", encoding="utf-8")
        try:
            _lock_file(lock_fh)

            if _verify_cached_so(so_path, digest_path):
                cache_hit = True
                _touch_best_effort(so_path)
            else:
                c_path.write_text(c_source, encoding="utf-8")
                tmp_fd, tmp_name = tempfile.mkstemp(
                    prefix=f".tmp_{cache_key}_", suffix=suffix, dir=str(cdir)
                )
                os.close(tmp_fd)
                tmp_so = Path(tmp_name)

                cmd, _ = build_compile_command(
                    compiler=compiler,
                    c_path=c_path,
                    out_path=tmp_so,
                    include_dirs=inc_dirs,
                    extra_compile_args=extra_args,
                    export_symbols=export_symbols,
                )

                proc = subprocess.run(
                    cmd,
                    stdout=subprocess.PIPE,
                    stderr=subprocess.PIPE,
                    text=True,
                )
                if proc.returncode != 0:
                    try:
                        tmp_so.unlink(missing_ok=True)
                    except OSError:
                        pass
                    raise SandboxCompileError(
                        f"Failed to compile SandboxApplication kernel ({backend_name}).\n"
                        f"Form: {form_description or '<unnamed>'}\n"
                        f"Generated C file: {c_path}\n"
                        f"Command: {' '.join(cmd)}\n"
                        f"Compiler stderr:\n{proc.stderr}"
                    )

                if os.name == "posix":
                    os.chmod(tmp_so, 0o700)
                digest = _sha256_file(tmp_so)
                os.replace(tmp_so, so_path)
                tmp_dig = cdir / f".tmp_{cache_key}.sha256"
                tmp_dig.write_text(digest + "\n", encoding="utf-8")
                os.replace(tmp_dig, digest_path)
        finally:
            _unlock_file(lock_fh)
            lock_fh.close()

        max_bytes = get_cache_max_bytes()
        if max_bytes is not None:
            enforce_cache_quota(cdir, max_bytes=max_bytes, protect_keys={cache_key})

    if is_distributed:
        data_communicator.Barrier()
        if rank != 0:
            cache_hit = _verify_cached_so(so_path, digest_path)
            if not cache_hit:
                raise SandboxCompileError(
                    f"Rank {rank} did not find compiled kernel '{so_path}' after Barrier."
                )

    elapsed = time.perf_counter() - t0
    return so_path, cache_key, cache_hit, elapsed


# ---------------------------------------------------------------------------
# HPC Cache Inspection, Clearing, LRU Quota Eviction & AOT Manifests
# ---------------------------------------------------------------------------

_KERNEL_LIB_SUFFIXES = (".so", ".dylib", ".dll")


def _scan_meta_by_key(cdir: Path) -> Tuple[Dict[str, List[Path]], List[Path]]:
    """Map cache_key -> list of native_meta_*.json files, plus list of orphaned/unparseable metas."""
    by_key: Dict[str, List[Path]] = {}
    orphans: List[Path] = []
    if not cdir.is_dir():
        return by_key, orphans
    for mp in sorted(cdir.glob("native_meta_*.json")):
        try:
            data = json.loads(mp.read_text(encoding="utf-8"))
            key = str(data.get("cache_key", ""))
            if key:
                by_key.setdefault(key, []).append(mp)
            else:
                orphans.append(mp)
        except (OSError, ValueError):
            orphans.append(mp)
    return by_key, orphans


def inspect_cache(cache_dir: Optional[Path] = None) -> Dict[str, object]:
    """Inspect all compiled SandboxApplication kernel artifacts in `cache_dir`."""
    cdir = Path(cache_dir) if cache_dir is not None else get_default_cache_dir()
    if not cdir.is_dir():
        return {
            "cache_dir": str(cdir),
            "exists": False,
            "num_kernels": 0,
            "num_meta_files": 0,
            "total_bytes": 0,
            "invalid_kernels": [],
            "entries": [],
        }

    meta_by_key, orphan_metas = _scan_meta_by_key(cdir)
    entries: List[Dict[str, object]] = []
    invalid_keys: List[str] = []
    total_bytes = 0
    seen_files: set = set()

    lib_files = [
        p for p in sorted(cdir.iterdir())
        if p.is_file() and p.name.startswith("sandbox_") and p.suffix in _KERNEL_LIB_SUFFIXES
    ]

    for so_path in lib_files:
        key = so_path.stem[len("sandbox_"):]
        c_path = cdir / f"sandbox_{key}.c"
        digest_path = cdir / f"sandbox_{key}.sha256"
        lock_path = cdir / f"sandbox_{key}.lock"
        metas = meta_by_key.get(key, [])

        sha_valid = False
        sha256_hex = ""
        try:
            if digest_path.is_file():
                expected = digest_path.read_text(encoding="utf-8").strip()
                actual = _sha256_file(so_path)
                sha256_hex = actual
                sha_valid = (actual == expected)
        except OSError:
            sha_valid = False

        if not sha_valid:
            invalid_keys.append(key)

        associated = [so_path]
        for aux in (c_path, digest_path, lock_path, *metas):
            if aux.is_file():
                associated.append(aux)

        entry_bytes = 0
        for fp in associated:
            seen_files.add(fp.name)
            try:
                entry_bytes += fp.stat().st_size
            except OSError:
                pass
        total_bytes += entry_bytes

        st = so_path.stat()
        entries.append({
            "cache_key": key,
            "so_path": str(so_path),
            "so_file": so_path.name,
            "c_file": c_path.name if c_path.is_file() else None,
            "digest_file": digest_path.name if digest_path.is_file() else None,
            "meta_files": [m.name for m in metas],
            "sha256": sha256_hex,
            "sha256_valid": sha_valid,
            "so_size_bytes": int(st.st_size),
            "size_bytes": int(entry_bytes),
            "mtime": float(st.st_mtime),
            "atime": float(st.st_atime),
        })

    # Include size of orphan meta files in total_bytes
    for om in orphan_metas:
        if om.name not in seen_files and om.is_file():
            try:
                total_bytes += om.stat().st_size
            except OSError:
                pass

    entries.sort(key=lambda e: float(e["mtime"]), reverse=True)
    num_metas = sum(len(v) for v in meta_by_key.values()) + len(orphan_metas)
    return {
        "cache_dir": str(cdir),
        "exists": True,
        "num_kernels": len(entries),
        "num_meta_files": num_metas,
        "total_bytes": int(total_bytes),
        "invalid_kernels": invalid_keys,
        "entries": entries,
    }


def _remove_kernel_artifacts(cdir: Path, key: str, metas: List[Path], dry_run: bool = False) -> Tuple[int, int]:
    """Delete all files belonging to a cache_key; returns (files_removed, bytes_freed)."""
    candidates = [
        *(cdir / f"sandbox_{key}{ext}" for ext in _KERNEL_LIB_SUFFIXES),
        cdir / f"sandbox_{key}.c",
        cdir / f"sandbox_{key}.sha256",
        cdir / f"sandbox_{key}.lock",
        *metas,
    ]
    removed = 0
    freed = 0
    for fp in candidates:
        if fp.is_file():
            try:
                sz = fp.stat().st_size
                if not dry_run:
                    fp.unlink(missing_ok=True)
                removed += 1
                freed += sz
            except OSError:
                pass
    return removed, freed


def clear_cache(
    cache_dir: Optional[Path] = None,
    max_age_days: Optional[float] = None,
    dry_run: bool = False,
) -> Dict[str, object]:
    """Clear all or expired SandboxApplication cache artifacts in `cache_dir`."""
    cdir = Path(cache_dir) if cache_dir is not None else get_default_cache_dir()
    if not cdir.is_dir():
        return {"removed_files": 0, "freed_bytes": 0, "remaining_kernels": 0, "dry_run": dry_run}

    now = time.time()
    cutoff = (now - float(max_age_days) * 86400.0) if max_age_days is not None else None
    meta_by_key, orphan_metas = _scan_meta_by_key(cdir)

    removed_files = 0
    freed_bytes = 0
    remaining_kernels = 0
    handled_keys: set = set()

    for p in sorted(cdir.iterdir()):
        if not p.is_file():
            continue
        if p.name.startswith("sandbox_") and p.suffix in _KERNEL_LIB_SUFFIXES:
            key = p.stem[len("sandbox_"):]
            handled_keys.add(key)
            mtime = p.stat().st_mtime
            if cutoff is None or mtime < cutoff:
                r, f = _remove_kernel_artifacts(cdir, key, meta_by_key.get(key, []), dry_run=dry_run)
                removed_files += r
                freed_bytes += f
            else:
                remaining_kernels += 1

    # Remove orphaned native_meta_*.json and temp files if expired or clearing all
    for p in list(orphan_metas) + [
        f for f in cdir.iterdir()
        if f.is_file() and (
            f.name.startswith(".tmp_")
            or f.name.startswith(".native_meta_")
            or (f.name.startswith("sandbox_") and f.stem[len("sandbox_"):] not in handled_keys)
        )
    ]:
        if p.is_file():
            mtime = p.stat().st_mtime
            if cutoff is None or mtime < cutoff:
                try:
                    sz = p.stat().st_size
                    if not dry_run:
                        p.unlink(missing_ok=True)
                    removed_files += 1
                    freed_bytes += sz
                except OSError:
                    pass

    return {
        "removed_files": int(removed_files),
        "freed_bytes": int(freed_bytes),
        "remaining_kernels": int(remaining_kernels),
        "dry_run": bool(dry_run),
    }


def enforce_cache_quota(
    cache_dir: Optional[Path] = None,
    max_bytes: int = 512 * 1024 * 1024,
    protect_keys: Optional[Iterable[str]] = None,
    dry_run: bool = False,
) -> Dict[str, object]:
    """Enforce an LRU disk quota (`max_bytes`) on `cache_dir` by evicting oldest kernels first."""
    cdir = Path(cache_dir) if cache_dir is not None else get_default_cache_dir()
    protected = set(protect_keys or ())
    info = inspect_cache(cdir)
    if not info["exists"]:
        return {
            "evicted_keys": [],
            "removed_files": 0,
            "freed_bytes": 0,
            "total_bytes_after": 0,
        }

    meta_by_key, orphan_metas = _scan_meta_by_key(cdir)
    active_keys = {str(e["cache_key"]) for e in info["entries"]}

    removed_files = 0
    freed_bytes = 0
    evicted_keys: List[str] = []

    # First prune orphan native_meta files whose shared library is already gone
    for key, metas in list(meta_by_key.items()):
        if key not in active_keys:
            for mp in metas:
                if mp.is_file():
                    sz = mp.stat().st_size
                    if not dry_run:
                        mp.unlink(missing_ok=True)
                    removed_files += 1
                    freed_bytes += sz
    for om in orphan_metas:
        if om.is_file():
            sz = om.stat().st_size
            if not dry_run:
                om.unlink(missing_ok=True)
            removed_files += 1
            freed_bytes += sz

    current_bytes = max(0, int(info["total_bytes"]) - freed_bytes)

    # Evict least-recently-used entries (oldest mtime first) until under quota
    lru_entries = sorted(info["entries"], key=lambda e: (float(e["mtime"]), float(e["atime"])))
    for entry in lru_entries:
        if current_bytes <= int(max_bytes):
            break
        key = str(entry["cache_key"])
        if key in protected:
            continue
        r, f = _remove_kernel_artifacts(cdir, key, meta_by_key.get(key, []), dry_run=dry_run)
        removed_files += r
        freed_bytes += f
        current_bytes = max(0, current_bytes - f)
        evicted_keys.append(key)

    return {
        "evicted_keys": evicted_keys,
        "removed_files": int(removed_files),
        "freed_bytes": int(freed_bytes),
        "total_bytes_after": int(current_bytes),
    }


def export_aot_manifest(
    cache_dir: Optional[Path] = None,
    manifest_path: Optional[Path] = None,
) -> Dict[str, object]:
    """Export a portable JSON AOT manifest for all valid compiled kernels in `cache_dir`."""
    import KratosMultiphysics.SandboxApplication as Sandbox

    cdir = Path(cache_dir) if cache_dir is not None else get_default_cache_dir()
    info = inspect_cache(cdir)
    if info["invalid_kernels"]:
        raise SandboxCompileError(
            f"Cannot export AOT manifest: invalid SHA-256 checksums for keys {info['invalid_kernels']}."
        )

    manifest = {
        "manifest_version": 1,
        "abi_version": int(Sandbox.SANDBOX_KERNEL_ABI_VERSION),
        "system": platform.system(),
        "machine": platform.machine(),
        "num_kernels": int(info["num_kernels"]),
        "kernels": [
            {
                "cache_key": e["cache_key"],
                "so_file": e["so_file"],
                "c_file": e["c_file"],
                "digest_file": e["digest_file"],
                "meta_files": list(e["meta_files"]),
                "sha256": e["sha256"],
                "so_size_bytes": e["so_size_bytes"],
            }
            for e in info["entries"]
        ],
    }

    if manifest_path is not None:
        mpath = Path(manifest_path)
        mpath.parent.mkdir(parents=True, exist_ok=True)
        mpath.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    return manifest


def verify_aot_manifest(
    manifest_path: Path,
    cache_dir: Optional[Path] = None,
) -> Dict[str, object]:
    """Verify every kernel & native metadata file listed in an AOT manifest against `cache_dir`."""
    mpath = Path(manifest_path)
    manifest = json.loads(mpath.read_text(encoding="utf-8"))
    cdir = Path(cache_dir) if cache_dir is not None else mpath.parent

    missing: List[str] = []
    mismatched: List[str] = []
    verified = 0

    for item in manifest.get("kernels", []):
        so_path = cdir / item["so_file"]
        if not so_path.is_file():
            missing.append(item["so_file"])
            continue
        actual = _sha256_file(so_path)
        if actual != item["sha256"]:
            mismatched.append(f"{item['so_file']} (expected {item['sha256']}, got {actual})")
            continue
        digest_file = item.get("digest_file")
        if digest_file and not (cdir / digest_file).is_file():
            missing.append(digest_file)
            continue
        meta_ok = True
        for mf in item.get("meta_files", []):
            if not (cdir / mf).is_file():
                missing.append(mf)
                meta_ok = False
        if meta_ok:
            verified += 1

    ok = (len(missing) == 0 and len(mismatched) == 0)
    return {
        "ok": ok,
        "manifest_path": str(mpath),
        "cache_dir": str(cdir),
        "verified_kernels": int(verified),
        "expected_kernels": len(manifest.get("kernels", [])),
        "missing_files": missing,
        "mismatched_files": mismatched,
    }
