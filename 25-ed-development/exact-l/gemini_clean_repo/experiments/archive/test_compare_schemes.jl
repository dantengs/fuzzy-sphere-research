using O5Vector, FuzzySphereCore, LinearAlgebra, SparseArrays, Random

# Include simple lanczos definition
include("test_lanczos_def.jl")

println("======================================================================")
println("        BENCHMARK: SCHEME A (Projected Lanczos) vs SCHEME B (Shifted Penalty Lanczos)")
println("======================================================================")

for N in [6, 8]
    println("\n>>>>>>>>>> SYSTEM SIZE N = $N <<<<<<<<<<")
    t0 = time()
    ctx = O5Vector.ExactLContext(N)
    prep = O5Vector.prepare_exact_l(N; L=2, M=0, q1=0, q2=0, parity=0, context=ctx)
    dim = length(prep.space)
    println("Exact-L stress space dim = $dim (assembly took $(round(time()-t0, digits=1))s)")
    
    C2 = prep.observables.C2
    coeff = prep.family.coefficients((U1=0.197, h1=-0.0985))
    H = sum(a .* t for (a, t) in zip(coeff, prep.family.terms))
    
    # Ground truth from dense or existing reference if N=6
    E_true = nothing
    if N == 6
        # True value from dense C2=0 projection
        F_c2 = eigen(Hermitian(Matrix(C2)))
        idx_0 = findall(x -> abs(x) < 1e-6, F_c2.values)
        W_true = F_c2.vectors[:, idx_0]
        H_red = Hermitian(W_true' * H * W_true)
        E_true = eigen(H_red).values[1]
        println("Reference Ground Truth E_stress: $E_true (C2=0 subspace dim = $(length(idx_0)))")
    end
    
    # -------------------------------------------------------------
    # SCHEME A: Implicit Chebyshev-Projected Lanczos
    # In each Lanczos matvec, we apply P_C2 * H * P_C2 (or project the initial vector and apply P*H*P)
    # -------------------------------------------------------------
    println("\n--- [Scheme A] Implicit Chebyshev Projected Lanczos ---")
    t_a_start = time()
    
    # Precompute Chebyshev filter polynomial parameters for C2=0
    # C2 has eigenvalues 0, 2, 5, 6, ... so center=0.0, gap=1.0, lo=1.0, hi=lamax
    # Let's estimate lamax of C2
    v_test = randn(MersenneTwister(1), dim); v_test ./= norm(v_test)
    lamax_c2 = 0.0
    for _ in 1:10
        w = C2 * v_test
        lamax_c2 = norm(w)
        v_test = w ./ lamax_c2
    end
    lamax_c2 *= 1.15
    # For a moderate degree polynomial filter to project on C2=0:
    deg_proj = 40
    println("Scheme A: C2 lamax ~ $(round(lamax_c2, digits=2)), Chebyshev degree = $deg_proj")
    
    # Filter function: maps v -> P_C2 * v
    # Using FuzzySphereCore._chebyshev_apply
    # center=0, lo=1.0, hi=lamax_c2
    proj_op(v) = vec(FuzzySphereCore._chebyshev_apply(C2, reshape(v, :, 1), 0.0, 1.0, lamax_c2, deg_proj))
    
    # Operator for Lanczos: A_proj(v) = proj_op(H * proj_op(v))
    # Note: to maintain symmetry and stay strictly in C2=0 space:
    A_op_scheme_a(v) = begin
        pv = proj_op(v)
        Hpv = H * pv
        proj_op(Hpv)
    end
    
    sol_a = simple_lanczos(A_op_scheme_a, dim; nev=1, maxiter=80, tol=1e-8)
    t_a = time() - t_a_start
    
    psi_a = sol_a.vector
    # Normalize after projecting once more
    psi_a = proj_op(psi_a)
    psi_a ./= norm(psi_a)
    E_a = real(psi_a' * (H * psi_a))
    c2_a = real(psi_a' * (C2 * psi_a))
    
    println("Scheme A Result:")
    println("  Time taken:       $(round(t_a, digits=3)) s")
    println("  Lanczos iters:    $(sol_a.iters)")
    println("  E_stress:         $E_a")
    println("  <C2> expectation: $c2_a")
    println("  Residual:         $(sol_a.residual)")
    if E_true !== nothing
        println("  |E - E_true|:     $(abs(E_a - E_true))")
    end
    
    # -------------------------------------------------------------
    # SCHEME B: Shifted Penalty Lanczos (H + mu * C2)
    # Directly apply (H + mu * C2) in Lanczos
    # -------------------------------------------------------------
    println("\n--- [Scheme B] Shifted Penalty Lanczos (H + mu * C2) ---")
    t_b_start = time()
    
    # Choose an optimal penalty mu
    # Gap in C2 is 2.0. If mu=3.0, the penalty gap is 6.0.
    mu = 4.0
    H_eff = H + mu * C2
    A_op_scheme_b(v) = H_eff * v
    
    sol_b = simple_lanczos(A_op_scheme_b, dim; nev=1, maxiter=150, tol=1e-8)
    t_b = time() - t_b_start
    
    psi_b = sol_b.vector
    psi_b ./= norm(psi_b)
    E_b = real(psi_b' * (H * psi_b))
    c2_b = real(psi_b' * (C2 * psi_b))
    
    println("Scheme B Result:")
    println("  Time taken:       $(round(t_b, digits=3)) s")
    println("  Lanczos iters:    $(sol_b.iters)")
    println("  E_stress:         $E_b")
    println("  <C2> expectation: $c2_b")
    println("  Residual:         $(sol_b.residual)")
    if E_true !== nothing
        println("  |E - E_true|:     $(abs(E_b - E_true))")
    end
end
