# =============================================================================
#  ising_v0.0.2: Stage 1 Parallel Acceleration Benchmark (N=18, 64 Cores)
# =============================================================================
using Printf, LinearAlgebra, TOML
import Arpack
using FuzzySphereLDiag

include("../src/ParallelSector.jl")
using .ParallelSector

const J = FuzzySphereLDiag.JScheme

println("="^78)
println("  ISING_V0.0.2: STAGE 1 PARALLEL ACCELERATION BENCHMARK")
println("  Comparing Serial J.Sector vs Parallel parallel_sector on N = 18")
println("  Julia Threads: ", Threads.nthreads())
println("  Node Hostname: ", gethostname())
println("="^78)
flush(stdout)

N = 18
h = 3.153
V0 = 4.75
V1 = 1.0

# -----------------------------------------------------------------------------
# Part A: Optimized Parallel Stage 1
# -----------------------------------------------------------------------------
println("\n[Stage 1 - Parallel] Constructing Sector with 64 threads...")
flush(stdout)
t0 = time()
s_parallel = parallel_sector(N, h, [V0, V1], 0, 1)
t_build_parallel = time() - t0
@printf("  Parallel Build time = %.3f s | Dim = %d | Channels = %d | Tasks = %d\n",
        t_build_parallel, s_parallel.dim, length(s_parallel.channels), length(s_parallel.tasks))
flush(stdout)

# -----------------------------------------------------------------------------
# Part B: Original Serial Stage 1
# -----------------------------------------------------------------------------
println("\n[Stage 1 - Serial] Constructing Sector with original J.Sector...")
flush(stdout)
t0 = time()
s_serial = J.Sector(N, h, V0, V1, 0, 1)
t_build_serial = time() - t0
@printf("  Serial Build time   = %.3f s | Dim = %d | Channels = %d | Tasks = %d\n",
        t_build_serial, s_serial.dim, length(s_serial.channels), length(s_serial.tasks))
flush(stdout)

speedup_stage1 = t_build_serial / t_build_parallel
@printf("\n>>> STAGE 1 SPEEDUP: %.2fx (%.2f s -> %.2f s)\n",
        speedup_stage1, t_build_serial, t_build_parallel)
flush(stdout)

# -----------------------------------------------------------------------------
# Part C: Verify Numerical Convergence
# -----------------------------------------------------------------------------
println("\n[Stage 3] Verifying ARPACK convergence on Parallel Sector...")
flush(stdout)
t0 = time()
ev_par = ising_solve_optimized(s_parallel; k = 2, tol = 1e-9)
t_solve = time() - t0
@printf("  ARPACK solve time = %.3f s\n", t_solve)
@printf("  E0 = %.12f, E1 = %.12f\n", ev_par[1], ev_par[2])

# Reference check
ref_E0 = -26.491495527281
diff_E0 = abs(ev_par[1] - ref_E0)
@printf("  Difference from verified reference E0: %.2e\n", diff_E0)
flush(stdout)

# Save results
out = Dict(
    "N" => N,
    "nthreads" => Threads.nthreads(),
    "t_build_serial_s" => t_build_serial,
    "t_build_parallel_s" => t_build_parallel,
    "speedup_stage1" => speedup_stage1,
    "t_solve_s" => t_solve,
    "E0" => ev_par[1],
    "E1" => ev_par[2],
    "diff_E0" => diff_E0
)
open("ising_v0.0.2_n18_benchmark.toml", "w") do io
    TOML.print(io, out)
end
println("Saved results to ising_v0.0.2_n18_benchmark.toml")
flush(stdout)
