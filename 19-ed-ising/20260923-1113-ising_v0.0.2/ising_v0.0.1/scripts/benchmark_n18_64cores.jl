# =============================================================================
#  Benchmark: N=18 3D Ising on 64 Cores
#  Comparing Original Exact-L vs Optimized Target-Partitioned Architecture
# =============================================================================
using Printf, LinearAlgebra, TOML
import Arpack
using FuzzySphereLDiag

include("../src/IsingOptimized.jl")
using .IsingOptimized

const J = FuzzySphereLDiag.JScheme

println("="^78)
println("  ISING_V0.0.1: N=18 64-CORE PARALLEL SCALING BENCHMARK")
println("  System Size N = 18 | Target k = 2 (Ground State & First Excited State)")
println("  Julia Threads: ", Threads.nthreads())
println("  Node Hostname: ", gethostname())
println("="^78)
flush(stdout)

N = 18
h = 3.153
V0 = 4.75
V1 = 1.0

# -----------------------------------------------------------------------------
# Stage 1: Build Sector
# -----------------------------------------------------------------------------
println("\n[Stage 1] Constructing Sector for N = $N...")
flush(stdout)
t0 = time()
sector = J.Sector(N, h, V0, V1, 0, 1)
t_build = time() - t0
dim = sector.dim
nchannels = length(sector.channels)
ntasks = length(sector.tasks)
@printf("  Sector Dim = %d | Channels = %d | Tasks = %d | Build time = %.3f s\n",
        dim, nchannels, ntasks, t_build)
flush(stdout)

# -----------------------------------------------------------------------------
# Stage 2: Operator Construction & Memory Comparison
# -----------------------------------------------------------------------------
println("\n[Stage 2] Constructing Operators...")
flush(stdout)

# A. Original Operator
t0 = time()
op_orig = J.SectorOperator(sector, J.workspace(sector)...)
t_op_orig = time() - t0
orig_buffer_mem = sum(sizeof(b) for b in op_orig.buffers) / 1024^2
@printf("  Original Operator: %d buffers, total buffer memory = %.2f MB\n",
        length(op_orig.buffers), orig_buffer_mem)

# B. Optimized Target-Partitioned Operator
t0 = time()
op_opt = TargetPartitionedOperator(sector)
t_op_opt = time() - t0
opt_scratch_mem = sum(sizeof(t) for t in op_opt.tmps) / 1024^2
pct_saved = 100.0 * (1.0 - opt_scratch_mem / orig_buffer_mem)
@printf("  Optimized Operator: 0 full buffers, scratch memory = %.4f MB (saved %.1f%% memory)\n",
        opt_scratch_mem, pct_saved)
flush(stdout)

# -----------------------------------------------------------------------------
# Stage 3: Matvec Benchmark (100 iterations)
# -----------------------------------------------------------------------------
println("\n[Stage 3] Benchmarking 100 Matrix-Vector Multiplications (Matvecs)...")
flush(stdout)

x_vec = randn(dim)
x_vec ./= norm(x_vec)
y_orig = zeros(dim)
y_opt = zeros(dim)

# Warm-up
mul!(y_orig, op_orig, x_vec)
mul!(y_opt, op_opt, x_vec)
diff_matvec = norm(y_orig - y_opt) / norm(y_orig)
@printf("  Matvec Numerical Agreement relative norm diff: %.2e\n", diff_matvec)
flush(stdout)

N_ITERS = 100

# Benchmark Original Matvec
t0 = time()
for _ in 1:N_ITERS
    mul!(y_orig, op_orig, x_vec)
end
t_orig_matvec = (time() - t0) / N_ITERS

# Benchmark Optimized Matvec
t0 = time()
for _ in 1:N_ITERS
    mul!(y_opt, op_opt, x_vec)
end
t_opt_matvec = (time() - t0) / N_ITERS

speedup_matvec = t_orig_matvec / t_opt_matvec
@printf("  Original Matvec:  %.3f ms / call\n", t_orig_matvec * 1000)
@printf("  Optimized Matvec: %.3f ms / call (Speedup: %.2fx)\n", t_opt_matvec * 1000, speedup_matvec)
flush(stdout)

# -----------------------------------------------------------------------------
# Stage 4: Full ARPACK Eigensolve Comparison
# -----------------------------------------------------------------------------
println("\n[Stage 4] Running Full ARPACK Eigensolve (k = 2)...")
flush(stdout)

# A. Solve with Optimized Operator
println("  -> Solving with Optimized Target-Partitioned Operator...")
flush(stdout)
t0 = time()
ev_opt = ising_solve_optimized(sector; k = 2, tol = 1e-9)
t_solve_opt = time() - t0
@printf("  Optimized Solve time = %.3f s\n", t_solve_opt)
@printf("  E0 = %.12f, E1 = %.12f\n", ev_opt[1], ev_opt[2])
flush(stdout)

# B. Solve with Original Operator
println("  -> Solving with Original Operator...")
flush(stdout)
t0 = time()
ev_orig = J.eigenvalues(sector; k = 2, dense_limit = 4000, tol = 1e-9)
t_solve_orig = time() - t0
@printf("  Original Solve time  = %.3f s\n", t_solve_orig)
@printf("  E0 = %.12f, E1 = %.12f\n", ev_orig[1], ev_orig[2])
flush(stdout)

# Summary
ediff_0 = abs(ev_orig[1] - ev_opt[1])
ediff_1 = abs(ev_orig[2] - ev_opt[2])
solve_speedup = t_solve_orig / t_solve_opt

println("\n" * "="^78)
println("  BENCHMARK SUMMARY RESULTS")
println("="^78)
@printf("  System Size: N = %d, Sector Dim = %d\n", N, dim)
@printf("  Julia Threads: %d cores\n", Threads.nthreads())
@printf("  Matvec Time:  Original = %.2f ms | Optimized = %.2f ms | Speedup = %.2fx\n",
        t_orig_matvec * 1000, t_opt_matvec * 1000, speedup_matvec)
@printf("  Buffer Memory: Original = %.2f MB | Optimized = %.4f MB\n",
        orig_buffer_mem, opt_scratch_mem)
@printf("  ARPACK Solve: Original = %.2f s | Optimized = %.2f s | Speedup = %.2fx\n",
        t_solve_orig, t_solve_opt, solve_speedup)
@printf("  Energy Eigenvalues:\n")
@printf("    E0 = %.12f (Diff: %.2e)\n", ev_opt[1], ediff_0)
@printf("    E1 = %.12f (Diff: %.2e)\n", ev_opt[2], ediff_1)
println("="^78)
flush(stdout)

results = Dict(
    "N" => N,
    "dim" => dim,
    "nthreads" => Threads.nthreads(),
    "t_orig_matvec_ms" => t_orig_matvec * 1000,
    "t_opt_matvec_ms" => t_opt_matvec * 1000,
    "speedup_matvec" => speedup_matvec,
    "orig_buffer_mem_MB" => orig_buffer_mem,
    "opt_scratch_mem_MB" => opt_scratch_mem,
    "t_solve_orig_s" => t_solve_orig,
    "t_solve_opt_s" => t_solve_opt,
    "solve_speedup" => solve_speedup,
    "E0" => ev_opt[1],
    "E1" => ev_opt[2],
    "ediff_0" => ediff_0,
    "ediff_1" => ediff_1
)
open("ising_n18_64cores_results.toml", "w") do io
    TOML.print(io, results)
end
println("Saved results successfully!")
flush(stdout)
