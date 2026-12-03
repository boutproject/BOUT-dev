3D Hasegawa-Wakatani model
==========================

Adds a simple Ohm's law to the 2D Hasegawa-Wakatani model,
so that second derivatives along the magnetic field appear in the model.
A 3D grid is then used to evolve drift-wave turbulence.


Profiling with ROCm ROCTx
------------------------

ROCTx is ROCm's equivalent of NVTX. Enable the optional host-side ranges in
an existing BOUT++ build (with examples enabled):

```sh
cmake -S . -B build_release_RAJA_HIP -DUSE_ROCTX=ON \
  -Drocprofiler-sdk-roctx_ROOT=/path/to/rocm
cmake --build build_release_RAJA_HIP --target hw3d -j
cd build_release_RAJA_HIP/examples/hasegawa-wakatani-3d
rocprofv3 --marker-trace --hip-trace --kernel-trace --output-format pftrace -- ./hw3d -d data
```

Use your ROCm installation prefix in place of `/path/to/rocm`.

The timeline includes solver host ranges such as `Solver::run_rhs`. Use the
GPU kernel trace to inspect device execution times.

See the [ROCTx documentation](https://rocm.docs.amd.com/projects/rocprofiler-sdk/en/latest/how-to/using-rocprofiler-sdk-roctx.html)
for the annotation API.

Profiling with NVIDIA NVTX
--------------------------

Rebuild BOUT++ and the example together to capture the full PVODE hierarchy:

```sh
cmake -S . -B build -DUSE_NVTX=ON -DBOUT_USE_PVODE=ON \
  -DNVTX3_INCLUDE_DIR=/path/to/nvtx/include
cmake --build build --target hw3d -j
cd build/examples/hasegawa-wakatani-3d
nsys profile --trace=nvtx,cuda,mpi -o hw3d ./hw3d -d data
```

Set `type = pvode` in the `[solver]` section of `data/BOUT.inp`.
Ranges follow `PvodeSolver::run` → `PvodeSolver::integrate` → `PVODE::CVode`
→ `CVStep` → `StepAttempt` → `CVnls` → `CVnlsNewton` → `CVNewtonIteration`
→ `NewtonIteration` → `CVSpgmrSolve` → `SpgmrSolve` → `GMRESIteration`.
Matrix-vector callbacks nest `PvodeSolver::rhs` and `Solver::run_rhs` beneath
these levels. Colors cycle automatically with nesting
depth: blue, cyan, green, yellow, orange, magenta, purple, then blue again.
Depth is tracked separately for each host thread. Scopes close automatically on
returns and exceptions, and introduce no GPU synchronization.

Both profiling options default to OFF. A standalone HW3D build uses the solver
ranges from its BOUT++ package.

See the [profiling tools](../../tools/profiling/README.md) for timing comparisons
and optional NVTX ranges inside SUNDIALS.
