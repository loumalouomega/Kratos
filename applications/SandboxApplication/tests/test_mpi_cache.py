"""Phase 6 tests: compile cache, 0700 permissions, SHA-256 verification, error diagnostics, locking, and MPI rank-0 protocol."""

import multiprocessing
import os
import stat
import tempfile
from pathlib import Path

import KratosMultiphysics.KratosUnittest as KratosUnittest

from KratosMultiphysics.SandboxApplication.compile_cache import (
    SandboxCompileError,
    compile_c_library,
)


_SIMPLE_C_KERNEL = r"""
#include <stdint.h>
void tabulate_test(double* A, const double* w, const double* c,
                   const double* coords, const int* entity_local_index,
                   const uint8_t* quad_perm, void* custom_data) {
    A[0] = 42.0;
}
"""


def _mp_worker_compile(args):
    cache_dir_str, c_src = args
    so_path, key, hit, elapsed = compile_c_library(
        c_source=c_src,
        backend_name="unit_test",
        package_versions={"test": "1.0"},
        cache_dir=Path(cache_dir_str),
        form_description="mp_race_test",
    )
    return str(so_path), key, hit


class _MockDataCommunicator:
    """Minimal mock of Kratos DataCommunicator for verifying rank-0 compile + Barrier protocol."""

    def __init__(self, rank: int, barrier_log: list):
        self._rank = rank
        self._barrier_log = barrier_log

    def IsDistributed(self) -> bool:
        return True

    def Rank(self) -> int:
        return self._rank

    def Barrier(self) -> None:
        self._barrier_log.append(self._rank)


class TestCompileCacheAndRobustness(KratosUnittest.TestCase):

    def test_cache_hit_permissions_and_tamper_detection(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            cache_dir = Path(tmpdir) / "sandbox_cache"

            # 1. Cold compile
            so1, key1, hit1, t1 = compile_c_library(
                c_source=_SIMPLE_C_KERNEL,
                backend_name="unit_test",
                package_versions={"test": "1.0"},
                cache_dir=cache_dir,
                form_description="simple_kernel",
            )
            self.assertFalse(hit1)
            self.assertTrue(so1.is_file())

            # 2. Verify 0700 permissions on POSIX
            if os.name == "posix":
                mode = stat.S_IMODE(os.stat(cache_dir).st_mode)
                self.assertEqual(mode, 0o700)

            # 3. Warm cache hit
            so2, key2, hit2, t2 = compile_c_library(
                c_source=_SIMPLE_C_KERNEL,
                backend_name="unit_test",
                package_versions={"test": "1.0"},
                cache_dir=cache_dir,
                form_description="simple_kernel",
            )
            self.assertTrue(hit2)
            self.assertEqual(key1, key2)
            self.assertEqual(so1, so2)
            self.assertLess(t2, t1)

            # 4. Tamper with cached .so -> SHA-256 check MUST reject before dlopen
            with open(so1, "ab") as fh:
                fh.write(b"TAMPERED_BYTES")
            with self.assertRaises(SandboxCompileError) as ctx:
                compile_c_library(
                    c_source=_SIMPLE_C_KERNEL,
                    backend_name="unit_test",
                    package_versions={"test": "1.0"},
                    cache_dir=cache_dir,
                    form_description="simple_kernel",
                )
            self.assertIn("SHA-256 mismatch", str(ctx.exception))

    def test_compile_error_diagnostics(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            cache_dir = Path(tmpdir) / "sandbox_err_cache"
            bad_c = "void broken_kernel(void) { this_is_not_valid_c_syntax_at_all ??? }"
            with self.assertRaises(SandboxCompileError) as ctx:
                compile_c_library(
                    c_source=bad_c,
                    backend_name="unit_test",
                    package_versions={"test": "1.0"},
                    cache_dir=cache_dir,
                    form_description="my_broken_pde_form",
                )
            msg = str(ctx.exception)
            self.assertIn("my_broken_pde_form", msg)
            self.assertIn(".c", msg)
            self.assertIn("error", msg.lower())

    def test_concurrent_multiprocess_compile_locking(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            cache_dir = Path(tmpdir) / "sandbox_mp_cache"
            ctx = multiprocessing.get_context("spawn")
            with ctx.Pool(processes=4) as pool:
                results = pool.map(
                    _mp_worker_compile,
                    [(str(cache_dir), _SIMPLE_C_KERNEL) for _ in range(4)],
                )
            keys = {r[1] for r in results}
            paths = {r[0] for r in results}
            self.assertEqual(len(keys), 1)
            self.assertEqual(len(paths), 1)
            self.assertTrue(Path(results[0][0]).is_file())

    def test_mpi_rank0_compile_and_barrier_protocol(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            cache_dir = Path(tmpdir) / "sandbox_mpi_cache"
            barriers = []

            # Rank 0 compiles and hits Barrier
            comm0 = _MockDataCommunicator(rank=0, barrier_log=barriers)
            so0, key0, hit0, _ = compile_c_library(
                c_source=_SIMPLE_C_KERNEL,
                backend_name="unit_test",
                package_versions={"test": "1.0"},
                cache_dir=cache_dir,
                form_description="mpi_test",
                data_communicator=comm0,
            )
            self.assertFalse(hit0)
            self.assertIn(0, barriers)

            # Rank 1 skips compiling, hits Barrier, and verifies the rank-0 artifact
            comm1 = _MockDataCommunicator(rank=1, barrier_log=barriers)
            so1, key1, hit1, _ = compile_c_library(
                c_source=_SIMPLE_C_KERNEL,
                backend_name="unit_test",
                package_versions={"test": "1.0"},
                cache_dir=cache_dir,
                form_description="mpi_test",
                data_communicator=comm1,
            )
            self.assertTrue(hit1)
            self.assertEqual(so0, so1)
            self.assertEqual(key0, key1)
            self.assertIn(1, barriers)

    def test_cross_platform_compile_commands(self):
        from KratosMultiphysics.SandboxApplication.compile_cache import (
            build_compile_command,
            shared_library_suffix,
        )

        # Linux / GCC
        self.assertEqual(shared_library_suffix("linux"), ".so")
        cmd_lin, _ = build_compile_command(
            "gcc", Path("k.c"), Path("k.so"), include_dirs=["/inc"], platform_name="linux"
        )
        self.assertIn("-shared", cmd_lin)
        self.assertIn("-fPIC", cmd_lin)
        self.assertIn("-lm", cmd_lin)

        # macOS / Apple Clang
        self.assertEqual(shared_library_suffix("darwin"), ".dylib")
        cmd_mac, _ = build_compile_command(
            "clang", Path("k.c"), Path("k.dylib"), include_dirs=["/inc"], platform_name="darwin"
        )
        self.assertIn("-dynamiclib", cmd_mac)
        self.assertNotIn("-lm", cmd_mac)

        # Windows / MSVC cl.exe
        self.assertEqual(shared_library_suffix("win32"), ".dll")
        cmd_win, _ = build_compile_command(
            "cl.exe",
            Path("k.c"),
            Path("k.dll"),
            include_dirs=["C:/inc"],
            platform_name="win32",
            export_symbols=["tabulate_a", "tabulate_b"],
        )
        self.assertIn("/LD", cmd_win)
        self.assertIn("/Drestrict=__restrict", cmd_win)
        self.assertIn("/Fe:k.dll", cmd_win)
        self.assertIn("/EXPORT:tabulate_a", cmd_win)
        self.assertIn("/EXPORT:tabulate_b", cmd_win)

    def test_mpirun_shared_and_node_local_cache(self):
        import shutil
        import subprocess
        import sys

        mpirun = shutil.which("mpirun")
        if mpirun is None:
            self.skipTest("mpirun not available on PATH")

        script = Path(__file__).resolve().parent / "test_mpi_distributed.py"
        for mode in ("shared", "node_local"):
            with self.subTest(cache_mode=mode):
                with tempfile.TemporaryDirectory() as tmpdir:
                    cmd = [
                        mpirun,
                        "--oversubscribe",
                        "-np",
                        "2",
                        sys.executable,
                        str(script),
                        "--mode",
                        mode,
                        "--cache-dir",
                        tmpdir,
                    ]
                    proc = subprocess.run(
                        cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True
                    )
                    self.assertEqual(
                        proc.returncode,
                        0,
                        msg=f"mpirun ({mode}) failed:\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}",
                    )
                    ok_lines = [ln for ln in proc.stdout.splitlines() if "MPI_RANK_OK" in ln]
                    self.assertEqual(len(ok_lines), 2)


if __name__ == "__main__":
    KratosUnittest.main()
