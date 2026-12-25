using FuzzySphereCore, SO5DQCP, O5Vector, Dates

println("=================================================================")
println("    BENCHMARK v0.2.0: DQCP & O5 (N=9) END-TO-END VALIDATION")
println("    Date: $(now()) | Threads: $(Threads.nthreads())")
println("=================================================================")

# ----------------- Part 1: DQCP N=9 Benchmark -----------------
println("\n>>> [1/2] RUNNING SO5 DQCP N=9 BENCHMARK (v0.2.0)...")
t0_dqcp = time()
gc_start = Base.gc_live_bytes()

# Build sector with StrippedSector (MemoryGovernance enabled)
t_b0 = time()
sector = SO5DQCP.build_sector(9; two_L=0, q1=0, q2=0)
t_build = time() - t_b0
println("  • Sector build time: $(round(t_build, digits=2)) s (dim = $(sector.dim))")

# Symmetry isometry
t_i0 = time()
isom = SO5DQCP.compact_isometry(sector)
t_isom = time() - t_i0
println("  • Compact isometry time: $(round(t_isom, digits=2)) s (compact_dim = $(isom.compact_dimension))")

# Operator action & solve
family = SO5DQCP.affine_family(sector; compact=true, isometry=isom, parallel=true)
H_dqcp = SO5DQCP.at(family, -0.915)

t_s0 = time()
sol_dqcp = FuzzySphereCore.lowest_states(H_dqcp; nev=3, tol=1e-8, atol=1e-7)
t_solve = time() - t_s0
println("  • Eigensolve time: $(round(t_solve, digits=2)) s")

total_dqcp_time = time() - t0_dqcp
E_dqcp = sol_dqcp.E
println("  ✔ DQCP N=9 Done! Total time: $(round(total_dqcp_time, digits=2)) s")
println("    Energies E0..E2: $(E_dqcp)")

# Historical baseline check for DQCP N=9:
# energies = [12.482947731823312, 14.903393854580422, 17.220290692214444]
# total_seconds = 218.45 s, build_seconds = 130.66 s, isometry_seconds = 54.56 s
E_dqcp_base = [12.482947731823312, 14.903393854580422, 17.220290692214444]
max_diff_dqcp = maximum(abs.(E_dqcp[1:3] .- E_dqcp_base))
println("    Diff from Historical Baseline: $(max_diff_dqcp)")

# Explicitly purge atomic caches
SO5DQCP.clear_atomic_caches!()
GC.gc(true)

# ----------------- Part 2: O5 Vector N=9 Benchmark -----------------
println("\n>>> [2/2] RUNNING O5 VECTOR MODEL N=9 BENCHMARK (v0.2.0)...")
t0_o5 = time()

# Prepare ExactL Space
ctx = O5Vector.ExactLContext(9)
t_prep0 = time()
prep = O5Vector.prepare_exact_l(9; L=0, M=0, q1=0, q2=0, parity=0, context=ctx)
t_prep = time() - t_prep0
println("  • ExactL Space prep time: $(round(t_prep, digits=2)) s (dim = $(length(prep.space)))")

# Filter using v0.2.0 FastChebyshev (tol=1e-9) + RealNeutral
t_f0 = time()
it_o5 = O5Vector.flavour_hw_isometry_iter(prep.space; casimir=0.0, C2=prep.observables.C2, tol=1e-9, real_arithmetic=true)
t_filt = time() - t_f0
println("  • FastChebyshev filter time: $(round(t_f0, digits=2)) s (degree = $(it_o5.degree), hw_dim = $(it_o5.dim))")

# Subspace Hamiltonians
coeff = prep.family.coefficients((U1=0.197, h1=-0.0985))
H_raw = sum(a .* t for (a, t) in zip(coeff, prep.family.terms))
H_sub = it_o5.W' * (H_raw * it_o5.W)

t_ed0 = time()
sol_o5 = FuzzySphereCore.lowest_states(H_sub; nev=4, tol=1e-9)
t_ed = time() - t_ed0
println("  • Subspace ED time: $(round(t_ed, digits=2)) s")

total_o5_time = time() - t0_o5
E_o5 = sol_o5.E
println("  ✔ O5 Vector N=9 Done! Total time: $(round(total_o5_time, digits=2)) s")
println("    Energies E0..E3: $(E_o5)")

# Historical baseline check for O5 N=9:
# E0..E3 = [0.4037019161195987, 0.4755662408316567, 0.5594198042252029, 0.5738633855236907]
E_o5_base = [0.4037019161195987, 0.4755662408316567, 0.5594198042252029, 0.5738633855236907]
max_diff_o5 = maximum(abs.(E_o5[1:4] .- E_o5_base))
println("    Diff from Historical Baseline: $(max_diff_o5)")

println("\n=================================================================")
println("                   BENCHMARK SUMMARY REPORT")
println("=================================================================")
println("DQCP N=9:")
println("  • Historical Time: 218.4 s  -->  v0.2.0 Time: $(round(total_dqcp_time, digits=1)) s")
println("  • Max Energy Diff: $(max_diff_dqcp)")
println("O5 N=9:")
println("  • Historical Filter Time (114 deg): 1281.7 s  -->  v0.2.0 Filter Time (80 deg): $(round(t_filt, digits=1)) s")
println("  • Max Energy Diff: $(max_diff_o5)")
println("=================================================================")
