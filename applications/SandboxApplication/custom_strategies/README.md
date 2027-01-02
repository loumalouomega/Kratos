# Custom Strategies

High-throughput assembly strategies tailored for `SandboxElement` meshes.

| File | Purpose |
| :--- | :--- |
| `sandbox_block_builder_and_solver.h` | `SandboxBlockBuilderAndSolver<TSparseSpace, TDenseSpace, TLinearSolver>` deriving from Kratos's `ResidualBasedBlockBuilderAndSolver`. Overrides `Build`, `BuildLHS`, and `BuildRHS` to pack homogeneous stateless `SandboxElement` chunks contiguously, invoke OpenMP-parallel SIMD batched C99 kernels (`SandboxBatchTabulateTensorFloat64`), and scatter directly into Kratos's global CSR matrix — transparently falling back to standard element-by-element assembly for heterogeneous, dynamic, complex, stateful, or custom-quadrature meshes. |
