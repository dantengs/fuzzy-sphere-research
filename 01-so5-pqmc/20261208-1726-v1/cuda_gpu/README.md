# Strict CUDA projector AFQMC

The C++17 library owns FP64 propagation, Metropolis updates, midpoint measurements, and unequal-time Wick contractions. Python supplies the reference physics tables and summarizes the returned per-chain statistics. The default binary targets the USTC0 A100 PCIe 40 GB.

## Build on USTC0

Run in an allocated GPU shell from the repository root.

```bash
module load lqcd/gpu/cuda/12.4 lqcd/gpu/gcc/12.2.1
nvcc --version
g++ --version
nvidia-smi --query-gpu=name,compute_cap,memory.total --format=csv
make -C cuda_gpu clean all ARCH=sm_80 CXXHOST="$(command -v g++)"
ldd cuda_gpu/libdqcp_cuda.so
```

CUDA 12.4.131 and GCC 12.2.1 are the target toolchain. The Makefile accepts `CUDA_HOME`, `NVCC`, and `ARCH=sm_89`. It builds a standalone C ABI library using cuBLAS, cuRAND, and the shared CUDA runtime. Use the driver library supplied by the GPU node. Keep the toolkit's `lib64/stubs` **out of** `LD_LIBRARY_PATH`. The default compiler settings enable binary64 FMA with `--prec-div=true --prec-sqrt=true`. Bounds select their rounding explicitly in device code. Dense products use complex FP64 cuBLAS or the Ampere FP64 MMA instruction.

For the per-kernel register and spill report:

```bash
set -o pipefail
make -BC cuda_gpu ARCH=sm_80 CXXHOST="$(command -v g++)" EXTRA_NVFLAGS=--ptxas-options=-v \
    2>&1 | tee cuda_gpu/build-sm80.log
if grep -Ei 'warning:|warning #[0-9]+|[1-9][0-9]* bytes spill (stores|loads)' cuda_gpu/build-sm80.log; then
    exit 1
fi
```

## Python entry points

```python
from cuda_gpu import CudaEngine, run_cuda_gpu

result = run_cuda_gpu(n=5, g=1., theta=1.6, slices=40, warmup=5, sweeps=10,
                      chains=256, seed=17, method="pcn", bridge_weight=.25,
                      angular=True, correlator_tau_steps=[0, 2, 4])
```

`run_cuda_gpu` accepts the production `run_gpu` options with `stabilization="full_qr"` and `verify_j=True`. It uses per-chain Philox streams on the selected CUDA device. `chunk_chains` sets an upper bound. The memory planner sizes the actual path, scratch, and output arrays against free device memory. Results include `chunk_chains`, `slice_update_ms_per_chain`, `correlator_ms_per_pair_per_chain`, and the usual measurement and correlator summaries. `peak_cuda_mem_mib` counts explicitly allocated engine buffers and the device error record. Vendor-internal allocations are outside that count.

For deterministic replay, construct `CudaEngine(n, g, dt)` and call `engine.run(initial_fields, noise, uniforms, ...)`. Fields have shape `[slices, chains, n_fields]`. Noise and uniforms have shapes `[warmup+sweeps, slices, chains, n_fields]` and `[warmup+sweeps, slices, chains]`. Replay returns the decision mask, final fields, weight and step histories, midpoint samples, per-pair Wick outputs, and correlator means. The wrapper also exposes individual kernels, including complete QR, SVD, transport budgets, and targets. The host matrix packing and pointer contracts are documented in `engine.h`.

## Kernel organization (v4)

- `cuda_common.cuh` supplies warp/block reductions, complex `mma.sync` (`m8n8k4`) helpers, and the one-ULP upward step used by the strict Banach certificate. Frobenius reductions scale by the largest component before summing squares. For certificate upper bounds, nonnegative divisions, products, sums, and roots round upward. The default fused/batched crossover switches to batched cuBLAS, Taylor-36, and blocked Compact-WY QR at `N >= 12` (`DQCUDA_FUSED_FRAME_MAX=11`, `DQCUDA_FUSED_EXPM_MAX=23`); rebuild with `-DDQCUDA_FUSED_N16` to restore the legacy `16/32` cutoff.
- `blocked_la.cuh` provides shared-memory packed blocked LU and recursive triangular inversion (`U^{-1} L^{-1} P`) on `mma.sync m8n8k4` for `N=17..64` (73,920 B dynamic shared memory at `N=48`).
- `transport_kernel.cuh` uses one cooperative block for small frames (`N <= 11` default). At `N >= 12`, a single batched GEMM advances both halves of the frame, `wy_factor_kernel<true>` performs blocked Compact-WY QR (`0 B` static + `79,872 B` dynamic smem at `N=48`, >= 2 CTAs/SM), `triangular_inverse_kernel` runs recursive doubling on `mma.sync`, and `transport_local_kernel` fuses the 5 residual/norm reductions into one pass. An optional `layer_error` parameter propagates outward-rounded multi-layer product residuals into all occupied, transverse, and `P`/`S` history bounds with zero overhead when `nullptr`.
- `svd_kernel.cuh` bidiagonalizes complex overlaps directly. Left and right reflectors update the trailing matrix cooperatively. The bidiagonal QR iteration uses zero shifts for ill-conditioned blocks and a trailing shift elsewhere. There is no normal-equation factorization or library dispatch boundary at 32.
- `banded_kernel.cuh` projects the field coefficients once per displacement and chain. `expm_kernel.cuh` uses shared-staged adaptive Padé (degrees 3–13) for `d <= 23` and pure-GEMM degree-36 Paterson–Stockmeyer Taylor (`threshold = 4.75`, 0 LU/TRSM, backward error `< 0.22 * 2^-53`) for `d >= 24` (batched path). `target_kernel.cuh` uses LU pivot logs for certified pCN components and padded 16×16 shared-memory adjoint tiling for `N=16..48`. MALA computes the full spectrum and solves only for resolved components with positive probability.
- `measure_kernel.cuh` and `correlators_kernel.cuh` implement the contact, angular, multipole, and Wick measurements. Effective operators are cached per endpoint, unequal-time triangular solves use a blocked `backward_solve_panel` for `N=16..48`, and Hahn ladder contractions accumulate through GEMM `beta`. Correlator denominators and numerators share a per-chain binary exponent.
- `path_layout.cuh`, `run_kernels.cuh`, `sampler.cuh`, and `engine.cu` own allocation, branch batching, sampling, and the chunk boundary. All `fused_frame(n)` products route through batch-independent kernels to preserve bitwise chunk invariance. `multi_gpu.py` supports native multi-GPU execution via `run_cuda_gpu(..., devices=[0, 1, ...])` with deterministic global chain ordering and Philox streams. The device checks the layer identity, complete frame, QR pivots, prefix Banach contraction, two-sided overlaps, bridge bounds, MH ratio, reweighting factor, cross-cut log determinant, projector idempotency, and measurement finiteness. The first device error identifies a batch lane and slice. The host commits a chunk's outputs only after the stream completes successfully.

## Certificate and replay audit

`neumann.cuh` certifies the binary64 overlap presented to the guard. Write `r` for an upper bound on `||I−OX||₂` and `μ` for an upper bound on `||X||₂`, where `X` is a trial inverse. If `r < 1`, the Neumann series gives `O⁻¹ = X (OX)⁻¹` and `||O⁻¹||₂ ≤ μ/(1−r)`. Subtraction and division round down in the lower bound `(1−r)/μ`. The bare check requires strict separation from the two-radius budget `δ`. A bridge must also clear `sqrt(eps) * scale` before it can bypass the full spectrum. An inconclusive lane runs the existing direct bidiagonal SVD and Weyl policy. A requested coordinate solve also requires usable LU factors.

For small overlaps, directed FMA intervals enclose each component of `I−OX`, including cancellation and subnormals. A diagonal trial inverse is sufficient for some matrices. The larger path computes a tiled product with a specified order of binary64 FMAs. Its residual includes an upward-rounded dot-product error proportional to `||O||F ||X||F` and an absolute gradual-underflow term. The numerical LU log determinant is `sum(log(abs(Uii)))`. Invertibility and log-determinant accuracy are separate properties.

The prefix radius retains the audited binary64 operation sequence and the two one-ULP outward steps. Coefficient upper bounds, threshold lower bounds, and normalized Frobenius reductions select explicit rounding intrinsics. The Neumann proof concerns the formed overlap. Frame uncertainty enters separately through the existing two-sided Weyl budget.

Let `k` index the updated layer and let `L[j]`, `R[j]` denote the **bare accumulated log volumes** at cut `j`. For the same accepted physical configuration the two local log weights (bare and mixture) both change in exact arithmetic by `2 * ((L[k+1] + R[k]) − (L[k+2] + R[k+1]))` when moving from slice `k` to `k+1`. Each branch prefactor already contains its volume difference relative to the bare branch. Equal physical weight does not establish a singular-value bound for the next normalized overlap. Accordingly, the cache retains each accepted **formed** overlap, its raw log determinant, and its certified lower bound. A bit-identical overlap can reuse both numbers after testing the new threshold. When the matrix changes, Weyl gives `σmin(Onew) ≥ lower_old − ||Onew−Oold||F`. A successful outward-rounded comparison saves the inverse and residual computation and still uses fresh LU pivot logs. Other lanes recertify. The mixture and MH ratio use the current prefactors in every case. The cache restarts at slice zero and at the midpoint.

`slice_graph.cuh` captures 2 reusable device-indexed graphs per chunk (one per half-path) at fixed device addresses, supporting arbitrary `L` without a 256-slice cap. Multi-sweep runs at `N <= 16` enable graphs by default; `DQCUDA_GRAPHS=0` selects direct launches and `DQCUDA_GRAPHS=1` enables graphs for larger sizes. Production pCN evaluates both old and proposed layers freshly (`2C` certified batch); `DQCUDA_OLD_TRANSPORT=1` runs a strict checkpoint audit against fresh `2C` (`DeviceError 408` on mismatch > `2^-40`), and `DQCUDA_PCN_CACHE=1` enables the replay overlap cache.

`DQCUDA_NWRAP=2` (default `1`, opt-in experimental prototype; see `NWRAP_DESIGN.md`) enables certified 2-layer grouped frame stabilization on non-measured pCN sweeps with directed-FMA product residuals (`e_P`), product $J$-defect checks, unnormalized interior Weyl budgets, and fail-closed `k=1` block replay on unresolved cuts. Because the scalar directed-FMA residual guard currently outweighs the reduced QR/inverse cost on A100, `DQCUDA_NWRAP=1` remains the default.

The complex tile kernel uses four real `m8n8k4` operations, with zero-filled edge tiles. Warp lanes supply A and B fragments and own two output columns at a time. [NVIDIA FP64 fragment layout](https://docs.nvidia.com/cuda/archive/12.4.1/parallel-thread-execution/index.html#matrix-fragments-for-mma-m8n8k4-with-f64-floating-point-type) · [NVIDIA cuBLAS graph capture](https://docs.nvidia.com/cuda/archive/12.4.1/cublas/index.html#cuda-graphs-support)

## Generic 2-point operators, coupling calibration, and 3-point OPE

The native CUDA library mirrors the C++17 generic operator and three-point OPE ABI (`cpp_cpu/operators.py`, `cpp_cpu/ope.py`, `cpp_cpu/ope_analysis.py`, `cluster/g_cal_analysis.py`) without loading `libdqcp_cpu.so` or importing PyTorch:

- **Generic 2-point operator plans (`operators_kernel.cuh`, `spin_plan.cuh`, `scaled.cuh`, `plan_validation.cuh`, `plan_accumulator.cuh`)**: supports all 8 opcodes (`OP_SPIN_FLIP_1BODY`, `OP_DIAG_1BODY`, `OP_PAIR_SINGLET_BLOCK`, `OP_PAIR_STRESS`, `OP_SPIN_RAISING_PURE`, `OP_SPIN_RAISING_INSERTED`, `OP_SPIN_RAISING_CUSTOM_MATRIX`, and 5-component $M=-2..+2$ `[T_V0, T_V2]` `OP_PAIR_STRESS_GEVP`, plus `OneBodyCustomMatrix`), extended-exponent one-sided Jacobi `SpinSVD` + `ExclusionDP`, `anchor_grid_step` mesh alignment, streaming xfloat `PlanAccumulatorView`, and native multi-GPU (`devices=[...]`). Standalone primitive: `measure_pair_gpu(...)`.
- **GPU coupling calibration (`run_gpu_g_calibration.py`, `calibration_shards.py`)**: blind PQMC $g$-scan campaigns (`--suite ed_g_cal` for `N=5, 8, 12` and `--suite large_n_g_cal` for `N=16, 20, 24`) with `calibration_operators(n)`, aligned coarse/fine Richardson meshes, atomic sharded xfloat archives, and direct handoff to `cluster.g_cal_analysis.analyze_calibration` / `load_blind_comparison`.
- **GPU 3-point OPE (`triple_operators_kernel.cuh`, `triple_spin.cuh`, `triple_onebody.cuh`, `triple_singlet.cuh`, `triple_validation.cuh`, `ope_output.py`, `run_gpu_ope.py`)**: builds shared 3-time-point Green functions from the same certified forward/backward frames and chain weights as the required 2-point normalization pairs, supporting `TripleSpinRaisingPure` (with `PureSum` + compensated `pure_wedge_volume`), `Triple1Body` (`flip_diag_flip` / `diag_diag_diag`, including `ward_Q`, `J_phi_phi`, `dphi_J_phi`), and `TripleSpinRaisingPairSinglet` (`V0`/`V2`/`V4`/`stress` with both fast block-exponent and wide heterogeneous-exponent `> 2^450` fallbacks). Compact production (`store_raw_ope=False`) streams per-chain xfloat `triple_sums` and `pair_sums` across single or multiple GPUs. Standalone primitive: `measure_triple_gpu(...)`.

```bash
# Generic 2pt + coupling calibration + 3pt OPE tests
python -B -m unittest -v cuda_gpu.test_gpu_g_cal cuda_gpu.test_gpu_ope

# GPU coupling calibration plan / run
python -B -m cuda_gpu.run_gpu_g_calibration --suite ed_g_cal --out-dir out_gcal --devices 0,1 --list-tasks

# GPU 3-point OPE plan / run
python -B -m cuda_gpu.run_gpu_ope --suite ed_ope --out-dir out_ope --devices 0,1 --list-tasks
```

## Tests and A100 measurements

Use the cluster Python environment with NumPy, SciPy, mpmath, and CUDA-enabled PyTorch. Run from the repository root.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -B -m unittest -v cuda_gpu.test_cuda_parity
python -B -m unittest -v cuda_gpu.test_gpu_g_cal cuda_gpu.test_gpu_ope
python -B -m unittest -v cuda_gpu.test_v4_wp1 cuda_gpu.test_v4_wp2 cuda_gpu.test_v4_wp3 cuda_gpu.test_v4_wp4 cuda_gpu.test_v4_nwrap
python -B -m cuda_gpu.bench_v4 --suite full --output cuda_gpu/v4_bench.json
python -B -m cuda_gpu.benchmark_cuda_vs_torch --suite smoke --chains 16
```

The parity and v4 suites check native primitive results, Taylor-36 vs Padé-13 accuracy, blocked Compact-WY QR and recursive triangular inversion across `N=12..128`, `layer_error` perturbation enclosures, deep transport, reusable `SliceGraphs` up to `L=328`, bitwise chunk invariance across `N=1..11`, native multi-GPU (`devices=[...]`), `DQCUDA_NWRAP=2` paired replay and `k=1` block fallback, one-orbital analytical/ED values, Richardson extrapolation, bit-exact outward rounding, and exponent shifts of ±1800. Torch replay uses a strict absolute `1e-12` gate for fields, weights and midpoint outputs. Its correlator summary gate is `1e-12 * (1 + abs(reference))`, accounting for extensive channels such as `phi_para`.

The benchmark records both backends' actual chain counts and chunk sizes. Direct wall speedups apply to matched workloads. For a capped Torch run, use the separately labeled per-chain rates. Compare v4 against v3 and matched `cpp_cpu` runs with the same slice count, number of chains, bridge settings, and anchor count. Occupancy, register allocation, and speedup depend on the compiled kernels and launch shapes.

For path counts in replay and benchmark JSON, rebuild with `EXTRA_NVFLAGS=-DDQCUDA_PROFILE_CERTS`. `certified_without_svd` and `fallback_svd` count the matrix lanes offered to the optimized policy. The fallback fraction is `fallback_svd / (certified_without_svd + fallback_svd)`. `unconditional_svd` includes MALA spectra. `exact_cache_hits` counts full determinant reuse and `perturbed_cache_hits` counts changed matrices that reused a spectral margin. A masked SVD launch can perform zero factorizations. Use an uninstrumented binary for final throughput measurements.

## Batched crossover (`N >= 12` default)

On USTC0 A100, the batched cuBLAS + Taylor-36 + Compact-WY QR path outperforms the fused single-CTA path starting at `N=12` (`+11.3%` at `N=12`, `+35.3%` at `N=14`, `+61.5%` at `N=16` for `C=1024, L=40`), so `N >= 12` (`DQCUDA_FUSED_FRAME_MAX=11`, `DQCUDA_FUSED_EXPM_MAX=23`) is the default. To A/B test against the legacy `N <= 16` fused cutoff, rebuild with `EXTRA_NVFLAGS=-DDQCUDA_FUSED_N16` (force rebuild via `make -BC` because Make does not track command-line flags).

`retained_chain_sweeps_per_second` divides chains times post-warmup sweeps by synchronized wall time, including warmup, measurements, transfers, and summaries. Match those settings to the CPU run when comparing node throughput.
