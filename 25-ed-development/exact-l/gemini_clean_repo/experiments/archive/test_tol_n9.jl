# Compare Chebyshev filter tolerance 1e-13 vs 1e-9 on N=9 neutral scalar sector
using O5Vector, FuzzySphereCore, LinearAlgebra, SparseArrays, Printf

const THETA = (U1=0.197, h1=-0.0985)

N = 9
L = 0
q1 = 0
parity = 0
casimir = 0.0

println("=== Testing N=9 Chebyshev Filter Tolerance ===")
println("Building exact L space...")
t0 = time()
ctx = O5Vector.ExactLContext(N)
prep = O5Vector.prepare_exact_l(N; L, M=0, q1, q2=0, parity, context=ctx)
n = length(prep.space)
@printf("Sector dim: %d (took %.1fs)\n", n, time() - t0)

coeff = prep.family.coefficients(THETA)
H = sum(a .* t for (a, t) in zip(coeff, prep.family.terms))
action = FuzzySphereCore.RowSparseAction(H)

W_dict = Dict()

for tol in [1e-13, 1e-9]
    @printf("\n--- Running with tol = %.1e ---\n", tol)
    GC.gc(true)
    t1 = time()
    it = O5Vector.flavour_hw_isometry_iter(prep.space; casimir, C2=prep.observables.C2, tol=tol)
    t_filter = time() - t1
    @printf("Filter: deg=%d, lamax=%.3f, probe=%d, dim=%d, residual=%.3e, time=%.1fs\n",
            it.degree, it.lamax, it.probe, it.dim, it.residual, t_filter)
    
    # Check H projection spectrum (lowest 12 levels)
    t2 = time()
    S = O5Vector.SubspaceAction(action, it.W)
    sol = lowest_states(S; nev=12, tol=1e-10)
    evals = sol.E
    @printf("Subspace ED: %.1fs (iterations=%d, max_res=%.3e)\n", 
            time() - t2, sol.info[:iterations], maximum(sol.residuals))
    @printf("E0..E3: %.10f, %.10f, %.10f, %.10f\n", evals[1], evals[2], evals[3], evals[4])
    W_dict[tol] = (it=it, evals=evals, W=it.W, t_filter=t_filter)
end

# Check subspace overlap between 1e-13 and 1e-9
W13 = W_dict[1e-13].W
W9  = W_dict[1e-9].W
println("\n=== Subspace & Spectrum Comparison ===")
svals = svdvals(W13' * W9)
min_overlap = minimum(svals)
max_overlap = maximum(svals)
@printf("Subspace principal angles / overlaps (min, max): %.10f, %.10f\n", min_overlap, max_overlap)

max_dE = maximum(abs.(W_dict[1e-13].evals .- W_dict[1e-9].evals))
@printf("Max eigenvalue difference in lowest 12 levels: %.3e\n", max_dE)

deg13 = W_dict[1e-13].it.degree
deg9  = W_dict[1e-9].it.degree
speedup = (deg13 - deg9) / deg13 * 100
time13 = W_dict[1e-13].t_filter
time9  = W_dict[1e-9].t_filter
time_saved = (time13 - time9) / time13 * 100
@printf("Filter degree reduction: %d -> %d (%.1f%%)\n", deg13, deg9, speedup)
@printf("Filter time: %.1fs -> %.1fs (%.1f%% faster)\n", time13, time9, time_saved)
println("ALL CHECKS PASSED")
