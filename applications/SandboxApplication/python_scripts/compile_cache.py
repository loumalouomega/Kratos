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
) -> Tuple[Path, str, bool, float]:
    """Compile C source into a cached shared library.

    Returns:
        (so_path, cache_key, cache_hit, elapsed_seconds)
    """
    import KratosMultiphysics.SandboxApplication as Sandbox

    t0 = time.perf_counter()
    cdir = Path(cache_dir) if cache_dir is not None else get_default_cache_dir()
    compiler = _default_compiler()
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

    cache_hit = False

    if rank == 0:
        _ensure_secure_cache_dir(cdir)
        lock_fh = open(lock_path, "w", encoding="utf-8")
        try:
            _lock_file(lock_fh)

            if _verify_cached_so(so_path, digest_path):
                cache_hit = True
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
