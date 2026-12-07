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
Matrix-vector callbacks nest `PvodeSolver::rhs`, `Solver::run_rhs`, and
`HW3D::rhs` beneath these levels. The model ranges cover the potential solve,
`phi - n`, halo exchange, and RHS evaluation, including the RAJA kernel
launch. Bundled PVODE also records vector arithmetic and reductions, such as
`PVODE::N_VLinearSum`, `PVODE::N_VDotProd`, and `PVODE::N_VWrmsNorm`.
Colors cycle automatically with nesting
depth: blue, cyan, green, yellow, orange, magenta, purple, then blue again.
Depth is tracked separately for each host thread. Scopes close automatically on
returns and exceptions, and introduce no GPU synchronization.

Both profiling options default to OFF. A standalone HW3D build uses the solver
ranges from its BOUT++ package.

See the [profiling tools](../../tools/profiling/README.md) for timing comparisons
and optional NVTX ranges inside SUNDIALS.

CVODE CUDA vector operations
----------------------------

With BOUT++ CUDA and Umpire enabled, and a SUNDIALS installation exporting both
`SUNDIALS::nveccuda` and `SUNDIALS::nvecmpiplusx`, configure reports
`SUNDIALS CUDA/MPIPlusX vector backend enabled for CVODE`.
Reconfigure and rebuild on the GPU build host in the original module/Spack environment:

```sh
cmake -S . -B build_release_RAJA_CUDA_SUNGPU
cmake --build build_release_RAJA_CUDA_SUNGPU --target hw3d -j 8
```

In `data/BOUT.inp`, select the new backend explicitly:

```ini
[solver]
type = cvode
nvector = cuda
cvode_precon_method = none
```

The startup log must say
`Using SUNDIALS CUDA + MPIPlusX (GPU vector operations) N_Vector backend`.
`nvector=sundials` continues to select CPU parallel vectors. `nvector=cuda` is
currently implemented only for CVODE; PETSc/BBD preconditioners and Jacobian
export are rejected. User callbacks operate on BOUT++ fields as before.

CVODE's vector data live in CUDA device memory. GPU packing/unpacking kernels
connect them to BOUT++ fields with the same ordering and evolved boundary cells
as the CPU backend. BOUT++ field allocation is unchanged (currently Umpire pinned
memory); this does not move all model storage to GPU HBM. Packing and all
SUNDIALS vector operations (including reductions and cloned vectors) share a
nonblocking CUDA stream. State loads wait for unpacking before host boundary
conditions or user callbacks access fields. Callback state/derivative saves are
queued together without waiting for completion on the CPU; an event protects
field storage until the next load, timestep monitor, or teardown. Shallow field
references keep input allocations alive while packing reads them. Standalone
saves, including initialization and reset, remain synchronous.

One device-wide producer fence remains per callback save pair because user RHS,
preconditioner, and Jacobian code may use arbitrary streams. Vector basis
conversion retains an additional producer fence; scalar-only models skip it.
Set `solver:cuda_async_transfers=false` to compare against three device-wide
waits per transfer. Both modes use the same SUNDIALS stream and reduction policy.
Per-field tolerance and constraint arrays are uploaded during setup on that
stream; RHS state transfers do not stage through a host solution vector.
MPIPlusX performs inter-rank reductions without requiring CUDA-aware MPI. Each rank must have its intended CUDA device selected
by the job environment (for example, `CUDA_VISIBLE_DEVICES`).

Profile a short run on a GPU allocation:

```sh
cd build_release_RAJA_CUDA_SUNGPU/examples/hasegawa-wakatani-3d
nsys profile --trace=cuda,nvtx -o hw3d-cvode-cuda \
  ./hw3d -d data solver:type=cvode solver:nvector=cuda solver:nout=1
nsys stats --report cuda_gpu_kern_sum hw3d-cvode-cuda.nsys-rep
```

Look for SUNDIALS CUDA vector arithmetic and reduction kernels in addition to
HW3D's RAJA and Laplacian kernels. `sundials_cuda_pack` kernels perform field/vector
transfers. NVTX host ranges alone do not demonstrate vector offload.

Compare runs with `solver:cuda_async_transfers=true` and `false`, keeping all other
options fixed. For scalar-only callbacks, the optimized transfers reduce nine
device-wide waits per RHS callback to one producer fence, plus a stream wait for
state loading and a field-read event before host storage reuse. The Laplacian's
input and output waits are unchanged. Inspect `SundialsNVectorInterface::load_cuda`,
`SundialsNVectorInterface::save_cuda_pair`, `SundialsCudaPacking::wait_for_fields`,
and `SundialsCudaPacking::wait_stream` ranges alongside the CUDA timeline. Compare
final fields and solver evaluation counts as well as elapsed time; removed waits
may move useful GPU execution into a later range.

An analytic regression covers mixed 2D/3D fields, different evolved boundaries,
per-field tolerances, positivity constraints, scalar and vector basis conversion,
output/timestep monitor boundaries, synchronous/asynchronous transfers, user
preconditioner/Jacobian callbacks, and one/two MPI ranks. Direct ordering checks exercise nondefault-stream packing,
cloned vector policies, reductions, field-read events, and rejection of mismatched
streams. On a GPU allocation, with tests enabled (`BOUT_TESTS=ON`), build target
`test-cvode-cuda`, then run:

```sh
ctest --test-dir build_release_RAJA_CUDA_SUNGPU -R '^test-cvode-cuda$' --output-on-failure
```
