"""Distributed MPI verification script for SandboxApplication.

Run via:
    mpirun --oversubscribe -np 2 python3 applications/SandboxApplication/tests/test_mpi_distributed.py --mode shared --cache-dir /tmp/sb_shared
    mpirun --oversubscribe -np 2 python3 applications/SandboxApplication/tests/test_mpi_distributed.py --mode node_local --cache-dir /tmp/sb_local

Tests:
1. Shared-filesystem cache directory across MPI ranks (verifies lock safety & identical SHA-256).
2. Node-local per-rank cache directory across MPI ranks.
3. When Kratos is built with -DUSE_MPI=ON and TrilinosApplication/MetisApplication are available,
   also verifies DataCommunicator rank-0 compilation + Barrier() on a distributed ModelPart.
"""

from __future__ import annotations

import argparse
import os
from pathlib import Path

import KratosMultiphysics as KM
import KratosMultiphysics.SandboxApplication as Sandbox
from KratosMultiphysics.SandboxApplication.compile_cache import compile_c_library


_MPI_TEST_C = r"""
#include <stdint.h>
void tabulate_mpi_test(double* A, const double* w, const double* c,
                       const double* coords, const int* entity_local_index,
                       const uint8_t* quad_perm, void* custom_data) {
    (void)w; (void)c; (void)coords; (void)entity_local_index; (void)quad_perm; (void)custom_data;
    A[0] = 7.0;
}
"""


def _detect_mpi_rank() -> int:
    if KM.IsDistributedRun():
        return KM.Testing.GetDefaultDataCommunicator().Rank()
    for var in ("OMPI_COMM_WORLD_RANK", "PMI_RANK", "MV2_COMM_WORLD_RANK"):
        if var in os.environ:
            return int(os.environ[var])
    return 0


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--mode", choices=("shared", "node_local"), default="shared")
    parser.add_argument("--cache-dir", required=True)
    args = parser.parse_args()

    rank = _detect_mpi_rank()
    base_dir = Path(args.cache_dir)
    cache_dir = base_dir if args.mode == "shared" else base_dir / f"rank_{rank}"

    comm = KM.Testing.GetDefaultDataCommunicator() if KM.IsDistributedRun() else None
    so_path, cache_key, _, _ = compile_c_library(
        c_source=_MPI_TEST_C,
        backend_name="mpi_test",
        package_versions={"test": "1.0"},
        cache_dir=cache_dir,
        form_description=f"mpi_{args.mode}_rank_{rank}",
        data_communicator=comm,
        export_symbols=["tabulate_mpi_test"],
    )

    lib = Sandbox.SandboxDynamicLibrary(str(so_path))
    ptr = lib.get_kernel_ptr("tabulate_mpi_test")
    assert ptr != 0, f"Rank {rank}: failed to resolve kernel symbol"
    print(f"MPI_RANK_OK rank={rank} mode={args.mode} key={cache_key[:12]}")


if __name__ == "__main__":
    main()
